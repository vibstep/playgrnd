# Data and reference results: where everything is

Written 2026-11-19 for anyone (person or agent) who needs the recordings, the reference trajectories or the
SLAM Dunk results. Paths are on this machine.

**2026-11-20: the machine was reinstalled (Ubuntu 26.04) and the former data disk no longer exists.** All data now lives under
`~/data` (`VIO_DATA` overrides) and is regenerated with:
- `R/tools/tumvi_get.sh <seq> ...` — TUM-VI sequences (download + unpack);
- `R/tools/lamaria_get.sh <seq> ...` — LaMAria recordings (`.vrs`, Aria calibration, pseudo ground truth) and their
  conversion to `<seq>/raw` (bit-identical to the earlier conversion: a stored run is reproduced exactly);
- SLAM Dunk working directory `~/data/slam_dunk` (scripts copied over); its earlier results (TUM-VI and
  R_01/R_02/R_04) survive in `<external disk>/slam_dunk/results`, the common-format trajectories in `R/out/cmp/`.

Toolchain after the reinstall (no system compiler, make, numpy or root):
- compiler: gcc 12.4 of the conda environment `~/vio_ref/mamba/envs/vio` (with Eigen 3.4 and libdeflate):
  `R/build.sh [name]` builds `R/build/<name>`. The earlier binaries were gcc 13.3 builds; `R/build/fast_gcc13_b86aa7d`
  is the last of them and still runs. Outputs are bit-identical only between builds of the same compiler.
- Python 3.12: `~/vio_ref/mamba/envs/ovins/bin/python3.12`; the virtual environments (`R/venv` tracker,
  `~/vio_ref/aria_venv` Aria reader + numpy/scipy/matplotlib, `~/vio_ref/slam_dunk/venv`) point at it. The run scripts
  put `~/vio_ref/pybin` (a `python3` with numpy/scipy/matplotlib) first on `PATH`.

The external disk is exFAT: no symlinks, slow `du`.
Treat everything listed here as read-only unless you produced it.

`R` below stands for `<repo>/experiments/msckf_curvature_cpp/causal/sliding_marg/real`.

## 1. Recordings (TUM-VI)

Twelve sequences, 512×512, 16-bit: `room1 corridor1 slides1 magistrale1 outdoors1 … outdoors8`.

```
~/data/tumvi/dataset-<seq>_512_16/
  mav0/cam0/data/<timestamp_ns>.png      left camera, 20 Hz, 16-bit grey
  mav0/cam1/data/<timestamp_ns>.png      right camera
  mav0/imu0/data.csv                     t[ns], gyro xyz [rad/s], accel xyz [m/s^2], 200 Hz
  mav0/mocap0/data.csv                   t[ns], position xyz, quaternion w x y z (IMU pose; start and end of the
                                         sequence only, except room1 where it covers everything)
  dso/camchain.yaml                      Kalibr calibration (equidistant fisheye, camera-IMU extrinsics)
  dso/imu.txt, dso/gt_imu.csv, dso/cam0/times.txt, dso/cam0/vignette.png     inputs in DM-VIO's format
```

Two EuRoC sequences are in `R/data/V1_01_easy` and `R/data/V1_02_medium`.

Derived inputs of our estimator (not in git, regenerate with `R/klt_frontend.py`):

| file | content |
|---|---|
| `R/data/tumvi/<seq>anc_st.txt` | stereo corner tracks, anchor-refined KLT, 10 Hz; this is the variant all current results use |
| `R/data/tumvi/<seq>_st.txt`, `<seq>T2_st.txt` | older tracker variants |
| `R/data/tumvi/<seq>_kb.txt` | camera intrinsics (two lines: fx fy cx cy k1 k2 k3 k4), tracked in git |

Older track files are archived in `~/data/tumvi_tracks_archive`.

## 2. Trajectories of every system

All in one format, one line per pose: `t[s] x y z qx qy qz qw` (pose of the IMU in a gravity-aligned world frame).

| system | file | sequences |
|---|---|---|
| Basalt (stereo VIO) | `R/out/cmp/<seq>/ref_basalt.txt` | all 12 |
| DM-VIO (mono VIO) | `R/out/cmp/<seq>/ref_dmvio.txt` | all 12 |
| DM-VIO, further runs | `R/out/cmp/<seq>/dmvio_r<k>.txt` (+ `.sum`) | slides1 (4), corridor1 (3), room1 (3), outdoors5 (2), outdoors8 (2) |
| OpenVINS | `R/out/cmp/<seq>/ref_openvins.txt` | all but outdoors2 (empty file) |
| MSCEqF | `R/out/cmp/<seq>/ref_msceqf.txt` | all 12 |
| SLAM Dunk | `R/out/cmp/<seq>/ref_slamdunk.txt` | 8 (see section 3) |
| ours | `R/out/ph/<seq>_anc_vJ1<k>.txt` (+ `.log`, `.sum`) | all 12, k = 1…4 (1…6 on room1, corridor1, slides1) |

Our own files have 21 columns: `t[s] p(3) q(w,x,y,z) v(3) accel_bias(3) gyro_bias(3) n_obs n_points n_gated ms`
(note the quaternion order differs from the reference format).

Evaluation, identical for every system (ATE after SE3 alignment on the motion-capture segments):

```
python3 R/eval_traj.py ~/data/tumvi/dataset-<seq>_512_16/mav0 <trajectory.txt>
```

Other tools are in `R/tools/` (`enddrift.py` end offset, `yawgt.py` heading against motion-capture orientation,
`gtscale.py` metric scale, `sametraj.sh` bit-identity of two of our outputs). Builds of the reference systems are
under `~/vio_ref/` (DM-VIO, Basalt, OpenVINS, MSCEqF, SLAM Dunk); `R/run_seq.sh` and `R/tools/dmvio_repeat.sh`
hold the Basalt and DM-VIO commands.

## 3. SLAM Dunk

- Source and build: `~/vio_ref/slam_dunk/src` (commit `a7aaf6d`, built natively with
  `~/vio_ref/slam_dunk/build_native_conda.sh`, no Docker), Python environment `~/vio_ref/slam_dunk/venv`.
- Working directory: `~/data/slam_dunk/`
  - `rec/<seq>/` — the TUM-VI sequence converted to SLAM Dunk's recording layout (`cam0/ cam1/ imu0/
    calibration.json extraction.json`), all 12 sequences, 1.6 GB. Converter: `tumvi_to_recording.py`.
  - `results/<seq>/<tag>/` — one run (`frontend/`, `estimate/trajectory.txt`), with `<tag>.log` and `<tag>.status`
    (return code, wall time, ATE) next to it. 6.9 GB.
  - `results/<seq>/slamdunk_<tag>.txt` — the trajectory converted to the common format; the successful ones are
    copied to `R/out/cmp/<seq>/ref_slamdunk.txt`.
  - `run_seq.sh <seq> [tag]` — convert if needed, run `configs/full.json` on 4 pinned cores, convert, evaluate.
    `run_seq_seeded.sh` — same with an external trajectory as initialisation (`--seed`).
- What it is: an offline system. A Basalt-derived VIO on KLT tracks provides the start; RootSIFT matching between
  keyframes adds loop closures; a global bundle adjustment over all keyframes with IMU preintegration follows. It
  also estimates camera-1 extrinsic drift, IMU intrinsics and a camera–IMU time offset. So it is not a causal
  odometry system, and the error below is measured where its loop closes.

Results (ATE se3 in metres, one run each, wall time on 4 cores of a loaded machine):

| sequence | SLAM Dunk | wall (s) | ours, mean (runs) | DM-VIO, mean (runs) | Basalt |
|---|---|---|---|---|---|
| room1 | 0.005 | 657 | 0.026 (6) | 0.034 (4) | 0.106 |
| corridor1 | 0.010 | 428 | 0.177 (6) | 0.29 (4) | 0.208 |
| slides1 | 0.042 | 326 | 0.196 (6) | 0.25 (5) | 0.338 |
| magistrale1 | 0.097 | 535 | 0.78 (4) | 2.56 (1) | 1.72 |
| outdoors5 | 2.55 | 799 | 5.0 (4) | 9.6 (3) | 9.1 |
| outdoors6 | 9.22 | 1788 | 5.1 (4) | 32.0 (1) | 86.6 |
| outdoors7 | 1.87 | 1216 | 2.4 (4) | 5.6 (1) | 6.1 |
| outdoors8 | 3.38 | 678 | 2.1 (4) | 3.7 (3) | 11.6 |
| outdoors1 | failed | – | 2.8 (4) | 128 (1) | 296 |
| outdoors2 | failed | – | 2.9 (4) | 8.6 (1) | 55.4 |
| outdoors3 | failed | – | 2.3 (4) | 7.8 (1) | 36.7 |
| outdoors4 | failed | – | 1.4 (4) | 14.3 (1) | 11.6 |

The four failures: SLAM Dunk's own front-end VIO diverges after 2–4 minutes ("No healthy VIO startup"). On
outdoors4 every retry was run, including the dense 20 Hz one. On outdoors1–3 only the default frame rate was
tried; the dense retry is untested. Hybrid runs initialised from the Basalt trajectory (not its fixed
configuration, so not stored as `ref_slamdunk.txt`):

| sequence | ATE (m) | file |
|---|---|---|
| outdoors4 | 4.84 | `<external disk>/slam_dunk/results/outdoors4/slamdunk_seeded_basalt.txt` |
| outdoors3 | 9.04 | `<external disk>/slam_dunk/results/outdoors3/slamdunk_seeded_basalt.txt` |
| outdoors2 | failed twice (assertion in the tracking pass) | – |

## 4. Our estimator

- Code: `R/fast.cpp` (+ `photo.hpp`, `photo_members.inc`, `../farlift.cpp`, `../sliding.cpp`); method note with
  the full results and evidence: `R/../LIFTED_NOTE.md`.
- Best configuration: `R/run_best.sh <tag> <seq>` (output `R/out/ph/<seq>_anc_<tag>.{txt,log,sum}`).
- Build: `make -C R build/fast`. Regression check (output must stay bit-identical): `R/tools/regress.sh room1
  corridor1`, reference outputs in `R/ref/`.
- Figure of all results: `R/out/summary_cmp.png` (`python3 R/plot_summary.py vJ1`).

## 5. LaMAria (Project Aria glasses, ETH Zurich)

Benchmark site https://www.lamaria.ethz.ch, code https://github.com/cvg/lamaria. Three training sequences of the
controlled set (R_01_easy, R_02_easy, R_04_medium) were first downloaded on 2026-11-19; since 2026-11-20 the data is in
`~/data/lamaria/` (R_01 .. R_07 and two sequences of the additional set, `R/tools/lamaria_get.sh`):

```
~/data/lamaria/dl/<seq>/<seq>.vrs            raw recordings (the benchmark's ASL export is no longer downloaded)
~/data/lamaria/<seq>/
  pgt.txt                                         pseudo ground truth, 20 Hz: t[ns] p(3) q(x y z w), pose of the IMU (imu-right)
  pinhole_calibration.json, aria_calibration.json calibration as distributed (T_b_s = body(IMU) from sensor, quaternion x y z w)
  raw/                                            from the .vrs, written by R/tools/lamaria_vrs.py -- use this
    cam0/data/<t_ns>.png, cam1/data/<t_ns>.png    camera-slam-left / -right, 640x480 fisheye as recorded, 20 Hz, 8 bit
    cam{0,1}/data.csv, cam{0,1}/sensor.yaml       extrinsics to the IMU; intrinsics and aria_params (FisheyeRadTanThinPrism)
    imu0/data.csv                                 imu-right, 1 kHz, factory rectification and factory time offsets applied
    aria_cal.txt                                  per camera: fx fy cx cy k0..k5 p0 p1 s0..s3
    mocap0/data.csv                               pgt.txt in the layout eval_traj.py reads
  aria/                                           the benchmark's export: images undistorted to pinhole (758x572), raw IMU
```

URL pattern: `https://cvg-data.inf.ethz.ch/lamaria/{raw_data,asl_folder,pinhole_calibrations,aria_calibrations}/training/<seq>.{vrs,zip,json}`
and `…/ground_truth/pseudo_dense/<seq>.txt`. Reading a `.vrs` needs `projectaria_tools`: `~/vio_ref/aria_venv`.

What the benchmark's ASL export leaves out, and the raw recording has (factory calibration):
- IMU rectification: accelerometer bias (0.25, 0.21, 0.39) m/s2, gyro bias, gyro scale and axis errors up to 0.4 %;
- IMU time offsets: gyro 4.15 ms, accelerometer 3.12 ms late (measured independently from images and gyro:
  4.5-5 ms on the export, 0.5-1 ms after the correction; `R/tools/tdvision.py`);
- the fisheye images themselves (the pinhole images are resampled and stretched towards the edge).

The two cameras point 75 degrees apart; 28 % of an image is seen by the other camera. They are tracked as two
cameras with their own points, plus the points of the common region matched in both (`klt_frontend.py --aria
--stereo` rotates the second camera onto the first before matching).

Pipeline: `~/vio_ref/aria_venv/bin/python R/tools/lamaria_vrs.py <seq>.vrs <dir>`; `klt_frontend.py <dir>/raw
out.txt --aria --stereo --cam cam0|cam1 --t0 -2 --zero-bg --maxr 300 --mindist 22 --angular 2.5 --anchor 3`;
`R/tools/lamaria_merge.py a.txt b.txt out.txt`; `R/run_lamaria.sh <tag> <seq> raw2`. Tracks in `R/data/lamaria/`
(`<seq>raw2.txt`: both cameras), results in `R/out/lamaria/`. The pinhole route (`R/tools/lamaria_prep.py`, track
variants `cam0`, `two`) is kept for comparison only.

Results (2026-11-19; ATE in metres against `pgt.txt`, SE3 alignment, every run listed; `R/out/lamaria/<seq>_<variant>_<tag>.sum`).
All use the factory calibration only.

| sequence | two cameras, no shared points (`raw2ns`, tag n) | two cameras, shared corners (`raw2`, tag f) | one camera (`rawcam0`, tag f) |
|---|---|---|---|
| R_01_easy | 0.112 / 0.085 | 0.096 / 0.119 / 0.117 | 0.121 / 0.097 / 0.132 |
| R_02_easy | 0.783 / 0.459 | 1.252 / 0.972 / 0.590 | diverges (3 of 3) |
| R_04_medium | 0.379 / 0.519 | 1.038 / 1.122 / 0.941 | 0.650 / 1.169 / 1.855 |

`raw2ns` is `raw2` without the cross-camera observations; all with `PHSTEREO=0`. This is the best clean
configuration so far.

SLAM Dunk on the same recordings (`~/data/slam_dunk/run_lamaria.sh <seq>`: its own extraction of the `.vrs`
into `rec_lamaria/<seq>`, `configs/full.json`, 4 cores, 142-165 s wall; one run each). Trajectories in the common
format: `R/out/cmp/lamaria/<seq>_slamdunk.txt` (final) and `<seq>_slamdunk_vio.txt` (its causal front-end VIO alone).

| sequence | SLAM Dunk final (offline) | SLAM Dunk front-end VIO (causal) | ours (causal, `raw2ns`) |
|---|---|---|---|
| R_01_easy | 0.020 | 0.241 | 0.112 / 0.085 |
| R_02_easy | 0.110 | 0.479 | 0.783 / 0.459 |
| R_04_medium | 0.791 | 1.996 | 0.379 / 0.519 |

All six recordings downloaded so far, SLAM Dunk final and its front end (one run each; ATE m, and the relative
error per 5 s window in % of the distance, `R/tools/rpetime.py --summary`). The same pair of glasses made all of them.

| sequence | length | SLAM Dunk final: ATE / per-window | front-end VIO: ATE / per-window |
|---|---|---|---|
| R_01_easy | 145 s, 163 m | 0.020 / 0.38 % | 0.241 / 3.35 % |
| R_02_easy | 149 s, 180 m | 0.110 / 0.56 % | 0.479 / 1.95 % |
| R_03_easy | 158 s, 198 m | 0.011 / 0.28 % | 0.150 / 2.17 % |
| R_04_medium | 263 s, 316 m | 0.791 / 1.20 % | 1.996 / 4.50 % |
| R_05_medium | 308 s, 466 m | 0.114 / 0.54 % | 0.587 / 3.66 % |
| R_06_medium | 390 s, 617 m | 0.515 / 0.71 % | 3.479 / 5.52 % |

### 2026-11-20: sensor model and front-end extensions (estimator options, all off by default)

| option | what it adds |
|---|---|
| `CAL=<blocks>` | calibration states of the joint solve, kept through the marginalization with a factory prior and a random walk (values of the bundle-adjustment library `~/VIBA`; `CALROT`, `CALROTRW`, ... override). Blocks: `r0 r1` camera rotations, `t0 t1` camera positions, `gm` gyro matrix (9), `am` accelerometer scale + non-orthogonality (6), `td` camera-IMU time offset, `b1` biases / `e1` pose / `g1` gyro matrix of the second IMU. `CALCHK=1 HUBER=0` compares the gradient with central differences. |
| `IMU1=<seq>/raw/imu1` | second IMU (imu-left, `R/tools/lamaria_imu1.py`) as a second inertial factor on the same poses (lever arm; its own gyro gives the body rate at the frame ends) |
| `TREE=1` | extrinsics as a tree rooted at IMU-0: camera 0 hangs on IMU-1 (7 mm apart on the device), IMU-1 on IMU-0 (`e1` = the bend between the two sides), camera 1 on IMU-0 |
| `PHCAMS=2` | photometric points hosted in both cameras, `PHN` in each (before: camera 0 only; on Aria the right camera had only the 100 corner tracks) |
| `PHDORM=n` | track recovery: a lost photometric point with known depth stays in the estimator without observations for up to n frames, one per cell of a cube map of directions around the rig (`DORMCELL`, nearest kept, `DORMCAP`), and is searched for again in either camera (`PHDORMR` pixels around the prediction); a point leaving its host camera is followed into the other one |
| `MAP=1` | frozen landmark map: retired photometric points with reliable depth keep world position and template (one per `MAPVOX` voxel); later frames that should see one again search it around the prediction, find the common image offset of the camera's landmarks by consensus, and use the matches as observations of fixed world points (`MAPAGE` frames minimum age, `MAPW` weight, `MAPR` search radius, `MAPGATE`) |
| `WINIT=n` | initial bundle adjustment: the first n (<= 60) keyframes are not marginalized; every frame re-solves all of them, calibration included, before the sliding window takes over |
| `CALT0=s`, `BLURW=w0` | calibration blocks held at their prior for the first s seconds; observation weight 1/sqrt(1+(w/w0)^2) of the angular rate |
| `MARGDBG=<cost>` | reports marginalizations that leave the prior inconsistent |
| `CALROT1=s` | own factory prior (mrad) for the rotation of camera 1, which sits on the board of the body IMU |
| `MAPOBS=1 MAPLOG=<file>` | landmark matches are found and logged but not used by the estimator (input of `tools/posegraph.py`) |
| `OUTLAG=n`, `PRISIG=n`, `TILTRW=s`, `WUWALK=k`, `BA0=s` | fixed-lag output; what the prior claims to know (tilt, biases) every n frames; diffusion of the direction of gravity in the prior; bias walks times 1 + k exp(-t/30 s); initial accelerometer-bias sigma |

Tools: `R/tools/lamaria_get.sh` (download + convert), `lamaria_track.sh <seq> <variant> <t0>` (tracks of both
cameras, merged with and without shared points; the current variant is `rawY`, start 0.3 s), `lamq.sh <jobs file>`
(15 single-threaded runs in parallel), `lamtab.py <tag prefix>` (table of per-window error and ATE),
`gyroflex.py` (bend between the two IMUs from the gyros alone), `gyromat.py` (gyro matrix against ground truth),
`scaletime.py` (scale error per window, runs side by side), `errtime.py` (position error over time after one
alignment), `biastilt.py` (is the bias wander a tilt of the world frame?), `imudiff.py` (bias difference of the two
IMUs over time, from the raw data), `posegraph.py` (localization-layer prototype).

Results of 2026-11-20 on the four screening recordings (tracks `rawY`, start 0.3 s, `PHSTEREO=0`; gcc-12 builds
with the prior fix). Each entry: relative error per 5 s window in % of the distance, ATE in metres in brackets;
two runs per cell where two exist. `R/out/lamaria/<seq>_<variant>_<tag><k>.{sum,rpe}`, table with `tools/lamtab.py`.

| tag | configuration | R_01 | R_02 | R_03 | R_04 |
|---|---|---|---|---|---|
| C0 | no calibration, no shared points (`rawY2ns`) | 1.11 (0.23) / 1.04 (0.20) | 1.19 (0.28) / 1.25 (0.36) | 0.49 (0.05) / 0.46 (0.05) | 1.83 (0.99) |
| C1 | `CAL=r0r1`, shared corners (`rawY2`) | 0.49 (0.09) / 0.60 (0.10) | 0.76 (0.18) / 1.02 (0.34) | 0.65 (0.11) / 0.68 (0.11) | 1.01 (0.44) |
| F8 | C1 + `CALROT=1.5` (tighter factory prior) | 0.45 (0.10) / 0.49 (0.06) | 0.87 (0.34) / 0.89 (0.27) | 0.65 (0.10) / 0.60 (0.10) | 0.98 (0.40) |
| F7 | `CAL=r0` (camera 1 fixed) | 0.48 (0.06) / 0.61 (0.14) | 1.01 (0.27) / 1.44 (0.38) | 0.55 (0.07) / 0.51 (0.06) | 0.92 (0.35) |
| F4 | C1 + `CALT0=30` | 0.54 (0.06) / 0.54 (0.08) | 1.21 (0.43) / 1.22 (0.25) | 0.43 (0.05) / 0.46 (0.07) | 1.35 (0.54) |
| F5 | C1 + `BLURW=1` | 0.49 (0.09) / 0.53 (0.05) | 0.74 (0.21) / 1.38 (0.37) | 0.82 (0.15) / 0.77 (0.14) | 1.37 (0.74) |
| D3 | `CAL=r0r1gm` | 0.67 (0.15) / 0.54 (0.10) | 1.04 (0.32) / 0.94 (0.31) | 1.36 (0.09) / 1.33 (0.10) | 0.93 (0.42) / 0.81 (0.24) |
| D7 | `CAL=r0r1td` | 0.49 (0.12) / 0.62 (0.15) | 1.49 (0.47) / 1.16 (0.47) | 0.73 (0.12) / 0.61 (0.10) | 1.17 (0.53) / 0.99 (0.40) |
| F1 | C1 + `BAW=1e-4` | 0.72 (0.09) / 0.77 (0.08) | 1.87 (0.43) / 1.93 (0.89) | 0.76 (0.13) / 0.73 (0.12) | 1.05 (0.51) |
| C2 | C1 + `PHCAMS=2 PHN=250` | 0.60 (0.13) / 0.55 (0.14) | 1.85 (0.71) / 1.80 (0.72) | 0.67 (0.08) / 0.76 (0.10) | 1.82 (1.35) / 1.53 (0.92) |
| E1 | C1 + `PHDORM=300` | 0.63 (0.07) | 0.73 (0.25) | 0.74 (0.11) | 1.70 (0.81) |
| D6 | `TREE=1 CAL=r0r1e1b1g1`, second IMU | 0.86 (0.16) / 0.86 (0.15) | 1.83 (0.69) / 0.98 (0.36) | 0.66 (0.10) / 0.64 (0.12) | 1.46 (0.78) |
| M1 | C1 + `MAP=1` | 0.65 (0.04) | 0.85 (0.18) | 0.64 (0.04) | 0.98 (0.39) |
| M5 | C0 + `MAP=1` | 1.14 (0.08) | 1.52 (0.36) | 0.52 (0.03) | 1.69 (0.80) |
| – | SLAM Dunk, batch | 0.38 (0.02) | 0.56 (0.11) | 0.28 (0.01) | 1.20 (0.79) |

What these say:
- Estimating both camera rotations with shared corner points is the one consistent gain in local accuracy
  (mean per-window error 1.15 -> 0.78 %); a tighter factory prior is slightly better still.
- The landmark map halves the ATE of the two small-area recordings (R_01 0.10 -> 0.04 m, R_03 0.11 -> 0.04 m) and
  leaves the others unchanged: they do not revisit places.
- R_03 is hurt by calibrating during its first 20 s (vigorous head motion; the rotations settle 4-6 mrad from the
  values of the other recordings of the same glasses, with false confidence). Delaying calibration fixes R_03 but
  costs R_02 / R_04 the early vergence estimate.
- Tighter bias walks, the gyro matrix, the time offset, photometric points in the right camera, dormant points
  and the second IMU do not help as they stand; the tighter accelerometer bias walk is clearly worse.

Later the same day (tag K, binary with `CALROT1`): the right camera sits on the module of the body IMU, so its
rotation gets its own, tight factory prior (`CALROT1=.3` mrad) while the left one stays free. With both free, a
common tilt of the two cameras against the IMU about a horizontal axis is almost an accelerometer bias (8 mrad is
0.08 m/s2) and wandered by several mrad on R_03; an initial bundle adjustment (`WINIT=60`) did not remove that.

| tag | configuration | R_01 | R_02 | R_03 | R_04 |
|---|---|---|---|---|---|
| K1 | `CAL=r0r1 CALROT1=.3` | 0.44 (0.09) / 0.45 (0.07) | 0.88 (0.28) / 1.21 (0.29) | 0.45 (0.08) / 0.47 (0.07) | 1.05 (0.44) / 1.05 (0.45) |
| K5 | K1 + `WINIT=60` | 0.49 (0.08) / 0.61 (0.11) | 0.96 (0.24) / 0.70 (0.14) | 0.47 (0.05) / 0.52 (0.09) | 1.17 (0.43) / 1.07 (0.46) |
| K6 | K1 + `CALROT=6` (left camera looser) | 0.45 (0.06) / 0.48 (0.08) | 1.02 (0.45) / 1.06 (0.31) | 0.49 (0.07) / 0.46 (0.07) | 0.97 (0.43) / 0.91 (0.36) |
| H3 | C1 at 20 Hz (every frame, tracks `rawH`) | 1.05 (0.23) / 0.98 (0.18) | 1.19 (0.57) / 1.05 (0.28) | 1.42 (0.33) / 1.41 (0.32) | 1.60 (1.16) |
| I1 | `CAL=r0r1b1e1`, second IMU | 0.55 (0.11) / 0.60 (0.12) | 1.02 (0.49) / 1.42 (0.69) | 0.61 (0.11) / 0.62 (0.11) | 1.12 (0.45) / 1.06 (0.58) |

K1 is the configuration to build on (R_01 and R_03 are now within 0.07-0.18 % per window of the batch result).
Using every frame (20 Hz) is worse as it stands, and so is the second IMU.

Where the remaining error is (R_02, R_04): it is all metric scale (`scale rms` of `rpetime.py --summary` equals the
per-window error), and on R_02 it is the same in every run and every variant - one camera, no shared points,
corners only, second IMU, 20 Hz: `tools/scaletime.py` shows -2.5 % at 45-55 s and +1 % at 100-110 s in all of them,
where SLAM Dunk's batch is flat. A systematic effect of the data, not noise. The camera-IMU time offset is not it
(`CAL=..td` estimates 0 +- 0.2 ms on all four recordings). What goes with it: the accelerometer-bias estimate swings
by 40 mm/s2 over the recording in all these variants, and `tools/biastilt.py` shows the swing is, on R_02, a
horizontal acceleration of 19 mm/s2 that is fixed in the world, seen from the turning body - what a 2 mrad error in
the estimator's direction of gravity looks like. The other three recordings, which turn much more, show 0.1-0.4 mrad.

**IMU warm-up, measured without any estimator** (`R/tools/imudiff.py <sequence dir>`: accelerometer of IMU-1 minus
the one of IMU-0 carried to its place; the two sit on one frame). In every recording the difference of the two
accelerometer biases moves by 30-40 mm/s2 during the first 60-100 s (roughly exponential, time constant about
30 s) and the difference of the gyro biases by 2-4 mrad/s:

| recording | accel difference, x of IMU-1 (mm/s2) at 0-10 / 20 / 40 / 60 / 100 s | gyro difference, y (mrad/s) at 0 / 60 s |
|---|---|---|
| R_01 | 0 / 14 / 30 / 35 / 35 | 1.6 / -1.3 |
| R_02 | 13 / 25 / 32 / 40 / 40 | 1.5 / -0.5 |
| R_03 | 9 / 22 / 33 / 35 / 47 | 0.2 / -3.1 |
| R_04 | -4 / 17 / 23 / 30 / 33 | 2.7 / -0.1 |
| R_05 | 6 / 20 / 29 / 36 / 40 | 1.8 / -0.7 |

Which of the two IMUs moves cannot be told from the difference. A bias random walk of 1e-4 m/s2/sqrt(s) (the
bundle-adjustment library's) allows 0.8 mm/s2 in a minute. Blocks `wa`, `wg` (a term c exp(-t / 30 s) with
estimated amplitude) and `WUWALK` (looser walks while warming up) exist; on their own they did not help
(W1 `CAL=r0r1wawg`: R_01 0.53 (0.09), R_02 1.08 (0.17); with tight walks much worse).

Other things tried on 2026-11-20 that did not help: `OUTLAG` (fixed-lag output: identical to two decimals), a window
of 20 frames (`WIN=20`: clearly worse - R_01 1.05 / 0.89, R_02 1.36 / 2.37, R_04 1.92), a diffusion of the
direction of gravity in the prior (`TILTRW`), a pose graph over the odometry with the landmark matches as loop
constraints (`tools/posegraph.py`, prototype: R_01 9.1 cm -> 5.9 cm causal, 3.7 cm with the final solution; the
frozen map inside the estimator gives 4.4 cm).

The longer recordings with K1 / without calibration (C0), two runs each, against SLAM Dunk's batch:

| | R_05 (279 s, 304 m) | R_06 (390 s, 617 m) | R_07 |
|---|---|---|---|
| C0 | 1.40 (0.56) / 1.28 (0.58) | 1.43 (1.01) / 1.37 (1.25) | 2.56 (2.62) / 4.14 (4.69) |
| K1 | 1.08 (0.54) / 1.09 (0.54) | 1.66 (3.23) / 1.39 (2.31) | 2.12 (2.16) / 2.64 (2.08) |
| SLAM Dunk, batch | 0.54 (0.11) | 0.71 (0.52) | not run |

### 2026-11-20 (afternoon): the complete sensor model of the bundle-adjustment library

Direction given by the user: the model of `~/VIBA/visual_inertial_bundle_adjustment`, with its priors, random walks
and IMU noise, is the one to use on these glasses and the starting point for anything else. Implemented as
calibration blocks of `CAL` (all states of the joint solve, kept through the marginalization):

| block | states | prior sigma / walk per sqrt(s) (the library's values) |
|---|---|---|
| `r0 r1`, `t0 t1` | camera rotations and positions | 0.2 deg / 3.2e-6 rad; 0.4 mm / 1.75e-5 m |
| `i0 i1` | intrinsics of each camera, 15: f, cu, cv, k0..k5, p0, p1, s0..s3 (FisheyeRadTanThinPrism; projection Jacobians as in `lib/calibration/projections/FisheyeRadTanThinPrism.h`) | f, cu, cv 1 px / 1e-3; distortion 1e-3 / 1e-5 |
| `gm`, `am` | IMU model `N^-1 diag(1/s) raw - bias` with unit-row N (gyro: 3 + 6, accelerometer: 3 + 3, upper triangular), parametrized as in `lib/motion/preintegration/CompensateJac.cpp` | 1/s 1e-3 / 1e-5; N 0.2 deg / 1e-6 |
| `td`, `ta` | reference-to-IMU and accelerometer-to-gyro time offsets (first order: the camera is shifted for `td`, the accelerometer signal for `ta`) | 1 ms / 1e-5 s |

The library's IMU values in our units: `BAW=1e-4 BGW=1e-5 BA0=.03 BG0=8.7e-3 NA=3.282 NG=.949 GRAVITY=9.81`
(`NA`, `NG` scale the noise densities of the track file to 2.57e-3 m/s2/sqrt(Hz) and 1.66e-4 rad/s/sqrt(Hz)).
Differences that remain: the factory prior is our initial sigma, where the library spreads a 100 times weaker
prior over all frames (in a causal filter that would leave the first seconds without any); the samples are cut at
the frame times by the converter with the factory time offsets applied, the estimated offsets act to first order;
no rolling shutter (the SLAM cameras are global shutter) and no second IMU in this configuration.
`CALCHK=1 HUBER=0` verifies the gradient against central differences: the intrinsics and the time offset agree to
six digits, every inertial factor does too (`CALCHKIMU=<entry>` prints them one by one).

First results (one run each unless two are given; error per 5 s window in %, ATE in brackets):

| tag | configuration | R_01 | R_02 | R_03 | R_04 |
|---|---|---|---|---|---|
| K1 | `CAL=r0r1 CALROT1=.3`, our IMU values | 0.44 (0.09) / 0.45 (0.07) | 0.88 (0.28) / 1.21 (0.29) | 0.45 (0.08) / 0.47 (0.07) | 1.05 (0.44) / 1.05 (0.45) |
| Y1 | the same with the new binary | 0.54 (0.10) | 1.01 (0.21) | | |
| V1 | complete model, the library's IMU values | 1.53 (0.23) | 1.86 (1.01) | 1.15 (0.14) | 1.01 (0.37) |
| V2 | complete model, our IMU values | 0.86 (0.23) | 1.88 (0.51) | 0.87 (0.10) | 1.53 (0.59) |
| V5 | complete without the intrinsics, the library's IMU values | 0.82 (0.09) | 1.48 (0.41) | 0.85 (0.09) | 0.69 (0.20) |
| X8 | K1 with the library's IMU values | 0.89 (0.12) | 0.94 (0.21) | | |
| X2 / X3 / X4 / X5 | K1 plus one block: `i0i1` / `gmam` / `t0t1` / `tdta` | 0.62 / 0.59 / 0.54 / 0.54 | 1.80 / 1.61 / 1.36 / 1.44 | | |
| Y2 / Y3 / Y4 | the same blocks held at the factory values (sigma ~ 0) | 0.53 / 0.51 / 0.57 | 1.34 / 1.39 / 0.91 | | |

As it stands the complete model is worse than two camera rotations alone on the short recordings and better only
on R_04 without the intrinsics (0.69 %, 0.20 m: the best R_04 so far). Blocks held at the factory values reproduce
the baseline, so the machinery is not the cause: the freedom is. Two observations on why: the estimator reports
0.02 mrad for a camera rotation whose estimates differ by 1-3 mrad between recordings of the same glasses, and
before the first turn of R_02 it claims 0.2-0.3 mrad of tilt and 1-3 mm/s2 of accelerometer bias while its bias
estimate then moves by 30 mm/s2 (`PRISIG=n` prints these). The prior of this estimator is over-confident, and
weakly observable states then settle on wrong values instead of staying near their priors. Also note the spread
between identical configurations (K1 / Y1 on R_01: 0.44, 0.45, 0.54): single runs on a 150 s recording do not
resolve 0.1 %.

**Evening of 2026-11-20.** All seven recordings, two runs each (per-window % and ATE m): K1 0.44-2.6 % with ATE
0.08 / 0.28 / 0.08 / 0.44 / 0.54 / 2.8 / 2.1 m; complete model with the library's IMU values (V1) worse on
R_01-R_03, better on R_06 (1.2-1.3 %, 2.0 m) and R_07 (1.3 %, 0.3-0.4 m); the same without intrinsics (V5) 0.8 /
1.4 / 0.9 / 0.7-0.9 / 1.0 / 0.9 / 1.2 %, ATE 0.09 / 0.46 / 0.09 / 0.2 / 0.8 / 1.4 / 0.5 m.

`tools/calcorr.py` (which freed state goes with a larger error; deviations in prior sigmas, error relative to the
constrained run `C8` = `CAL=r0r1 CALROT1=.3` with the library's IMU values; needs `CALOUT=<file>`) found a defect:
the marginalization did not carry the intrinsics columns of the leaving frame's observations into the prior (the
estimator's own sigma of every intrinsics entry stayed at the prior). Fixed (`Z2`: R_01 0.98 / 0.80, R_02 1.49 /
1.01, R_03 0.96 / 0.96 against V1's 1.5, 1.9-3.4, 1.1). Also seen: camera positions wander by 4-7 prior sigmas
(2-9 mm) and go with the scale error; the gyro scale sits 3-4 sigmas from factory, the same in every recording
(real: `CALGSC` gives it its own, wider prior). The walk itself is right (`CALWALKCHK=1`: sigma after n steps equals
sqrt(sigma0^2 + t rw^2) for every entry, with the library's values).

**Batch reference with the bundle-adjustment library** (`~/vio_ref/viba_ref/`, built from a copy; converters for
SLAM Dunk runs on Aria recordings and for our estimator's output in `scripts/`; all tables in `out/REPORT.txt`,
calibration per window in `out/<seq>/calib_vs_time.csv`). Per-window error in % and ATE in m:

| | SLAM Dunk batch | the library started from it | ours (K1) | the library from ours (corner tracks only) |
|---|---|---|---|---|
| R_01 | 0.38 (0.020) | 0.22 (0.007) | 0.44 (0.091) | 0.49 (0.134) |
| R_02 | 0.56 (0.110) | 0.47 (0.096) | 0.88 (0.281) | 1.30 (0.358) |
| R_03 | 0.28 (0.011) | 0.20 (0.011) | 0.45 (0.081) | 0.39 (0.042) |
| R_04 | 1.20 (0.791) | 0.63 (0.530) | 1.05 (0.440) | 0.74 (0.339) |
| R_05 | 0.54 (0.114) | 0.39 (0.095) | 1.08 (0.540) | 0.60 (0.539) |
| R_06 | 0.71 (0.515) | 0.68 (0.564) | 1.66 (3.225) | 0.76 (2.833) |
| R_07 | - | - | 2.12 (2.158) | 1.28 (1.355) |

With the bias walks loosened 100 times in variance the batch shows the warm-up: accelerometer z of imu-right falls
by 27-41 mm/s2 and gyro y by 0.9-1.5 mrad/s in the first minute of every recording (the camera sensor warms by about
10 C over the same minute); at the default walk only a fraction shows and the bias steps sit 2-4 walk sigmas on one
side. Settled offsets from factory that agree between recordings: gyro scale 0.2-0.3 %, accelerometer-minus-gyro
time offset -1.2 to -1.55 ms (factory -1.02), accelerometer bias about (-13, 12, -48) mm/s2. Weakly determined even
in batch: accelerometer scale / non-orthogonality, principal points, camera rotations about x and y, camera
positions, the reference time offset.

`OBSLOG=<file>` writes the observations each frame ends with (corners, photometric points, and landmarks of the map
seen again under the id of the track they were), as input for the batch adjustment on top of our estimator.

### 2026-11-20/21: batch adjustment on top of the estimator, cross-camera tracks, more recordings

See also `FILTER.md` (what kind of estimator `fast.cpp` is) and `VIBA_CALIB.md` (the calibration tables of the batch
runs). Everything of the batch adjuster lives in `~/vio_ref/viba_ref/` (copy of `~/VIBA`, built there):
`out/<seq>/` = started from SLAM Dunk, `out_ours/<seq>/<tag>/` = started from our estimator run `<tag>`; each with
`traj.txt`, `eval.txt`, `calib_vs_time.csv`, `extrinsics_vs_time.csv`, `obs_diag.txt`; tables of the first rounds in
`out/REPORT.txt`. `R/tools/viba_top.sh <seq> <tag>` converts an estimator run that wrote `OBSLOG` and runs the
adjuster on it.

Estimator options of these rounds: `PHSTEREO=1` (every photometric point also observed in the other camera),
`PHXFOLLOW=1` (a point leaving its host camera is tracked on in the other), `PHCAMS=2 PHN=250` (points hosted in
both cameras), `STRIKES=3` (a gated observation is dropped, the track only after three), `MAP=1` now searches both
cameras. Tags: XA1 = `CAL=r0r1 CALROT1=.3 MAP=1 PHSTEREO=1 PHXFOLLOW=1`; XB1 = XA1 + `PHCAMS=2 PHN=250`; XG1 = XB1 +
`STRIKES=3`. Per-window error in % and ATE in m, one run each:

| | R_01 | R_02 | R_03 | R_04 | R_05 | R_06 | R_07 |
|---|---|---|---|---|---|---|---|
| SLAM Dunk open-loop VIO | 3.35 (0.241) | 1.95 (0.479) | 2.17 (0.150) | 4.50 (1.996) | 3.66 (0.587) | 5.52 (3.479) | - |
| SLAM Dunk batch | 0.38 (0.020) | 0.56 (0.110) | 0.28 (0.011) | 1.20 (0.791) | 0.54 (0.114) | 0.71 (0.515) | - |
| adjuster from SLAM Dunk | 0.22 (0.007) | 0.47 (0.096) | 0.20 (0.011) | 0.63 (0.530) | 0.39 (0.095) | 0.68 (0.564) | - |
| filter XA1 | 0.74 (0.06) | 1.58 (0.79) | 0.64 (0.03) | 1.14 (0.61) | 1.17 (0.58) | 1.20 (1.01) | 1.01 (0.58) |
| filter XB1 | 0.66 (0.04) | 2.04 (0.96) | 0.51 (0.03) | 0.98 (0.52) | 0.90 (0.24) | 1.21 (0.82) | 1.05 (0.82) |
| adjuster from XA1 | 0.22 (0.008) | 0.41 (0.143) | 0.21 (0.010) | 0.34 (0.117) | 0.42 (0.175) | 0.41 (0.615) | 0.38 (0.455) |
| adjuster from XB1 | 0.22 (0.006) | 0.56 (0.210) | 0.16 (0.008) | 0.36 (0.196) | 0.33 (0.079) | 0.36 (0.595) | 0.41 (0.391) |
| adjuster from XG1 | | 0.62 (0.231) | | | 0.34 (0.077) | 0.34 (0.512) | |

Before the cross-camera observations (tags A11 / B11: camera-0 points and re-acquired landmarks) the adjuster gave
0.25 / 0.61 / 0.19 / 0.41 / 0.49 / 0.37 %, and from corner tracks alone 0.49 / 1.30 / 0.39 / 0.74 / 0.60 / 0.76 %.
What was learned: the adjuster accepts 76-97 % of the re-acquired landmark observations (unbiased, noisier); the
scale dip of R_02 at 40-60 s goes away once the right camera carries a third to a half of the observations; the
filter itself gets worse on R_02 with the cross-camera observations (freeing the camera positions does not cure
it); the adjuster's result depends on the trajectory it starts from (it selects observations with it).

Photometric tracks are short (mean life 0.6-0.9 s): on R_06 they end by leaving the image (mean age 7 frames, 55 %
within five frames of creation), by the gate, by a failed template match. Tried: `STRIKES=3` (gate ends 108k -> 46k,
kept), `PHEXIT=n` (no new point where it would leave the image within n frames: longer tracks but worse on R_05 /
R_06, not adopted), `OBSLOGALL=1` (the log also holds dropped frames), `KFTIER=4,3,3` (window thinned by age instead
of content-chosen keyframes: filter 0.53 / 1.15 / 1.58 / 1.26 % on R_01 / R_02 / R_04 / R_05, not better).
The corner tracks are shorter still (median 2 frames; 57 % lost to the forward-backward check).

More recordings (2026-11-21): R_11_5cp (477 s, 476 m), R_12_10cp (1014 s, 1013 m), sequence_1_19 (918 s, 1002 m),
sequence_1_20 (1013 s, 1147 m). **Their `pgt.txt` is the pose of the device frame (= camera-slam-left), not of
imu-right, and sparse (0.2-1 s spacing)**: `rpetime.py` / `eval_traj.py` on the raw file are wrong for them. Use
`~/vio_ref/viba_ref/scripts/evaluate.sh <seq> traj.txt` (converts and resamples the ground truth into
`~/vio_ref/viba_ref/gt/<seq>/`; `viba_top.sh` goes through it). Reference results there (5 s error with the constant
body-frame rotation offset removed, ATE): SLAM Dunk batch 0.79 % (0.177 m), 0.81 % (0.224 m), 0.84 % (0.146 m),
1.02 % (0.509 m) for sequence_1_19, sequence_1_20, R_11, R_12; the adjuster from it 0.80 % (0.190), 0.83 % (0.264),
0.89 % (0.286), 1.10 % (0.830) - no gain here, and the 0.8-1.1 % level is probably the floor of this ground truth
(its orientation scatters 0.2-0.4 deg); SLAM Dunk open-loop VIO 3.3 % (2.2 m), 3.3 % (4.7 m), 9.8 % (7.3 m), 5.1 %
(6.3 m).

Bug found on the way (older than this work): a point that a head change carries behind the camera observing it had
its raw projection residual, thousands of sigmas, squared into the marginalization prior; through the hub this
moved every other point and the run diverged a few frames later. Such observations are now left out of the prior
(the solver already ignored them). It happened 8 times in one R_02 run and 113 times in TUM-VI corridor1.

Where along a sequence the error arises: `R/tools/rpetime.py <pgt.txt> 5 5 run.txt ...` (relative pose error per
5 s window).

What was learned about the remaining error (details in the session notes of 2026-11-19):
- The factory-calibrated accelerometer agrees with the ground truth to 0.2 % (`R/tools/imuscale.py`); the gyro is
  0.1-0.4 % high per axis after the factory rectification, the same on all three sequences
  (`R/tools/gyroscale.py`: about 0.998, 0.996, 0.998). Correcting it changes little.
- Points seen by both cameras, with the factory angle between the cameras, bias the scale by 4-8 % (the angle is
  off by about 2 mrad about camera 1's x axis). Refining that angle from the cross-camera residuals with poses and
  points held fixed (`C1ADAPT`, or the filter `C1SIG` / `C1RW` / `C1KAPPA`) does not work when the walk is tight:
  the residuals vanish at a wrong angle because the depths follow the angle. With a loose walk it only follows the
  IMU scale. The angle has to be a state of the joint solve, marginalized with the rest.
- Aria default IMU noise of the bundle-adjustment library (accelerometer 2.6e-3 m/s2/sqrt(Hz), bias walks 1e-4 and
  1e-5) is not better here than the values in `run_lamaria.sh`; a larger accelerometer noise is clearly worse.
- The start. These recordings never stand still: the IMU and images begin together, the auto-exposure settles
  during the first 0.2-0.3 s (first frames over-exposed), and the wearer moves from about 0.4 s. The pseudo ground
  truth is padded (constant) for its first 0.75 s. `--t0 -2` (the tracks above) starts 1.1 s in, while the device
  turns at up to 50 deg/s and moves at up to 0.9 m/s, with a zero-velocity prior of 0.1 m/s. Start variants
  (two cameras without shared points, `PHSTEREO=0`, two runs each; `--t0 0` = tracks `rawz*`, `--t0 0.3` = `rawy*`):

  | start | R_01 | R_02 | R_04 | one camera (cam0, no cross-camera matches): R_01 / R_02 / R_04 |
  |---|---|---|---|---|
  | 1.1 s (`--t0 -2`) | 0.112 / 0.085 | 0.783 / 0.459 | 0.379 / 0.519 | 0.101, 0.097 / diverges (5 of 5) / 0.650, 1.169 |
  | 1.1 s, `VEL0=1 TILT0=.1` | 0.130 / 0.148 | 0.875 / 0.464 | 0.513 / 0.454 | |
  | first frame (`--t0 0`) | 0.123 / 0.059 | 1.127 / 0.598 | diverges (4 of 4, exposure transient) | – / 0.968, 0.397 / – |
  | first frame, `VEL0=1 TILT0=.1` | 0.078 / 0.087 | 0.397 / 0.471 | diverges | |
  | 0.3 s (`--t0 0.3`) | 0.285 / 0.171 | 0.294 / 0.384 | 0.892 / 0.584 | 0.150, 0.131 / 0.470, 0.743 / 0.781, 1.360 |
  | 0.3 s, `VEL0=1 TILT0=.1` | 0.137 / 0.177 | 0.267 / 0.571 | 0.940 / 0.663 | |

  The start decides whether one camera survives R_02, and whether R_04 survives the first frame. It does not
  explain the two-camera error: whatever the start, the error is a metric scale that wanders by 2-3 % over tens
  of seconds, at different places in different runs (`R/tools/rpetime.py`), and the differences between the rows
  are within the spread of two runs. On R_04 every variant, and SLAM Dunk's front-end VIO, loses 1-2 m at 15-30 s,
  where the wearer walks from a sheltered spot into an open, dark square with only distant buildings.
- SLAM Dunk's start: its front-end VIO (Basalt-derived) begins at the first frame, attitude from one accelerometer
  sample, velocity zero as a guess with no prior on velocity or tilt, biases zero with weak priors; retries 1 s
  and 5 s later if unhealthy (not needed here). Its final accuracy comes from the batch adjustment, not the start.

### 2026-11-21: extrinsics tree with deformation modes, historical frames, second pair of glasses, corner tracker

Mechanisms are described in `FILTER.md` (sections "Historical frames" and "Camera extrinsics with the deformation
modes"); how the batch adjuster is run, also with the second IMU, in `VIBA_RUN.md`. Base configuration of every run
below: XG = `SIGPX=.3000001 PHSTEREO=1 PHXFOLLOW=1 MAP=1 PHCAMS=2 PHN=250 STRIKES=3`, plus the calibration blocks
named. Error per 5 s window in %, ATE in m, one run each (two runs of one configuration differ by 0.1-0.15 %).

**Extrinsics as a tree rooted at imu-right** (`CALFEM`; binary `fast_e1`). XG1 = `CAL=r0r1 CALROT1=.3` (rotations
only, diagonal priors); FA1 = `CAL=r0t0 CALFEM0=cal/fem_cam0.txt` (left camera with the six deformation modes, right
camera at factory); FB1 = FA1 + `r1t1 CALFEM1=cal/fem_cam1.txt` (right camera 1 mrad / 0.1 mm, almost no walk):

| | R_01 | R_02 | R_03 | R_04 | R_05 | R_06 | R_07 | mean |
|---|---|---|---|---|---|---|---|---|
| filter XG1 | 0.67 (0.047) | 1.87 (0.829) | 0.59 (0.030) | 1.07 (0.602) | 0.89 (0.238) | 1.21 (0.861) | 1.05 (0.735) | 1.05 (0.48) |
| filter FA1 | 0.62 (0.042) | 1.34 (0.556) | 0.57 (0.031) | 0.86 (0.475) | 0.95 (0.216) | 1.05 (0.684) | 1.19 (0.744) | 0.94 (0.39) |
| filter FB1 | 0.54 (0.040) | 1.81 (0.800) | 0.67 (0.036) | 0.60 (0.376) | 0.82 (0.141) | 0.88 (0.636) | 1.09 (0.634) | 0.92 (0.38) |
| adjuster from XG1 | 0.23 (0.006) | 0.62 (0.231) | 0.17 (0.008) | 0.35 (0.146) | 0.34 (0.077) | 0.34 (0.512) | 0.45 (0.248) | |
| adjuster from FA1 | 0.26 (0.008) | 0.53 (0.140) | 0.19 (0.010) | 0.37 (0.225) | 0.34 (0.071) | 0.38 (0.307) | 0.46 (0.311) | |
| adjuster from FB1 | 0.24 (0.007) | 0.60 (0.205) | 0.19 (0.010) | 0.35 (0.220) | 0.33 (0.063) | 0.35 (0.527) | 0.42 (0.285) | |

- Filter: both tree variants about 10 % better locally and 20 % in ATE on average; one seed, so suggestive only
  (second seed: tags FA2 / FB2 / XG2). After the adjuster: no difference.
- With the right camera at factory (FA1) the filter moves the left camera's position by 0.4-1.5 mm, i.e. 4-10 prior
  sigmas on the translation-heavy modes (baseline stretch, fore-aft S-bend), in every recording; the toe stays within
  1.4 sigma. Same disagreement as `glasses_fem/EXTRINSICS_MODEL.md` lists against the batch adjuster (its open point 1).
- (`evaluate.sh` fails for R_07: it has no SLAM Dunk copy, and falls into the branch for sparse ground truth.
  R_07's ground truth is dense and of imu-right: evaluate it with `rpetime.py` / `eval_traj.py` directly.)

**Two pairs of glasses.** sequence_1_19 / sequence_1_20 are another device than R_01..R_12 and sequence_4_11
(camera serials ...2a1c0001 / ...201c0001 against ...130c0001 / ...230f0001; gyro scale error -0.4 % on y instead of
+0.45 % on x). Left-camera rotation against factory, from the batch adjuster started from SLAM Dunk (mrad, camera axes):

| | R_01 | R_05 | R_07 | R_11 | R_12 | sequence_4_11 | sequence_1_19 | sequence_1_20 |
|---|---|---|---|---|---|---|---|---|
| left camera | 1.5 0.7 -3.5 | 2.8 0.4 -4.0 | -0.8 1.8 -3.3 | 6.2 -0.6 -4.4 | 7.7 0.5 -4.3 | 3.4 -1.1 -3.4 | 7.8 8.2 3.1 | 7.4 6.8 2.8 |
| right camera | -1.2 0.6 -1.1 | -1.8 -1.5 -1.2 | 0.1 0.2 -1.2 | -1.3 -1.0 -1.0 | -2.0 -1.7 -1.1 | -2.2 -2.0 -0.3 | -2.5 1.5 -0.7 | -2.7 0.5 -0.6 |

- On the first device the x component (the toe) changes by 5-8 mrad between sessions, as the deformation model says.
- On the second device the left camera is 11 mrad from factory, 7-8 mrad of it about y, where the deformation prior
  allows 1.3 mrad. Our filter finds the same (9.2 7.1 4.2 with the plain 3.49 mrad prior). First minute of
  sequence_1_20 (5 windows, tracks `rawS2`): FA 1.25 %, FB 0.72 %, plain rotations 0.41 %, plain with `CALROT=15
  CALROT1=1` 0.39 %. The deformation prior as it stands is too tight for this device (its static allowance of 1 mrad
  per axis would have to be several mrad).

**Start-up on the second device** (why XA1 diverged on sequence_1_20; first 300-600 frames, velocity grows from the
first second): diverges with points hosted in one camera (`PHCAMS=1`) whatever else is set - default or wide
extrinsics priors, `STRIKES=3`, `VEL0=1 TILT0=.1`, `WINIT=30`, `CALT0=5`, start 2 s later, the new corner tracks, no
calibration, no cross-camera observations at all (two cameras as two mono cameras + IMU also diverges). Survives with
`PHCAMS=2 PHN=250` and either `STRIKES=3` or wide priors (`CALROT=15 CALROT1=1`), or without calibration states.
So on a device whose stereo extrinsics are 11 mrad off, the start needs points hosted in both cameras; the XA family
(`PHCAMS=1`) should not be used. R_12_10cp XA1 diverged later (frame ~1800), not analysed.

**Four more recordings, our pipeline** (5 s error with the constant frame rotation removed; the filter trajectories
must be converted to `t x y z qx qy qz qw` before `evaluate.sh`, which otherwise reads the quaternion wrongly):

| | sequence_1_19 | sequence_1_20 | R_11_5cp | R_12_10cp |
|---|---|---|---|---|
| SLAM Dunk open-loop VIO | 3.32 (2.21) | 3.30 (4.72) | 9.75 (7.29) | 5.05 (6.27) |
| SLAM Dunk batch | 0.79 (0.177) | 0.81 (0.224) | 0.84 (0.146) | 1.02 (0.509) |
| adjuster from SLAM Dunk | 0.80 (0.190) | 0.83 (0.264) | 0.89 (0.286) | 1.10 (0.830) |
| filter XG1 | 1.26 (1.81) | 1.13 (0.98) | 1.45 (0.42) | 2.13 (3.46) |
| adjuster from XG1 | 0.84 (0.966) | 0.80 (0.395) | 0.98 (0.251) | 1.13 (2.955) |

Local error after the adjuster is at the level of SLAM Dunk batch; ATE on the 1 km recordings is 2-5 times worse
(nothing closes the loops). The landmark map was full (`MAPMAX` 40000) after about a fifth of these recordings.

**Historical frames** (`HIST=1`; binary `fast_h2`). XG1 = frozen world map; HB1 = XG1 + `HIST=1`; HC1 = HB1 +
`MAPORDER=1 MAPMAX=200000`; XO1 = XG1 + `MAPORDER=1 MAPMAX=200000`. Filter: 5 s error (ATE; end drift, m):

| | R_01 | R_03 | R_05 |
|---|---|---|---|
| XG1 | 0.67 (0.047; 0.013) | 0.59 (0.030; 0.028) | 0.89 (0.238; 0.509) |
| HB1 | 0.74 (0.052; 0.015) | 0.47 (0.025; 0.040) | 0.89 (0.298; 0.390) |
| HC1 | 0.67 (0.046; 0.015) | 0.44 (0.023; 0.038) | 1.08 (0.394; 0.401) |
| XO1 | 0.69 (0.045; 0.014) | 0.62 (0.035; 0.024) | 1.01 (0.296; 0.364) |
| adjuster from HB1 | 0.23 (0.006) | 0.19 (0.010) | 0.32 (0.083) |

- On these three (small areas, revisited all the time) historical frames are level with the frozen world map; R_03
  is better locally, within what one run can show. The mechanism does what it should: the oldest historical pose
  stays within 1-2 mm, intermediate ones are corrected by 1-40 cm at revisits, the present takes the correction.
- First attempt (tag HA1, binary `fast_h1`): the drift noise was put on the historical poses instead of the head.
  Re-observations then moved the old poses and the output drifted more than with the frozen map (end drift 0.081 /
  0.151 / 1.433 m). Without any drift noise the prior claims 2 mm for a pose 18 s old and nothing can be corrected.
- Analytic gradients on the historical poses agree with numeric ones (`CALCHK=1 HUBER=0`). Cost: 1.5 times the
  time per frame with 12 historical frames.
- The test that matters is on the long recordings (tags HC1 / XO1 on R_11_5cp and sequence_1_19): running.

**Corner tracker** (`klt_frontend.py`, all new options off by default; variant `rawK` = `--gyro --xzncc --epi2 4
--mindist 15 --reacq2 3 --reacq2-zncc .85`; tools `tools/trackstats.py`, `tools/xcambias.py`). Old `rawY2` -> `rawK2`
on R_02 / R_05 / R_06: median track 2 -> 4 frames, tracks above 3 s 7.8 -> 11.6 %, 4.4 -> 5.8 %, 5.1 -> 6.6 %;
shared points per frame 4-11 -> 36-39; triangulation outliers above 5 px 6-7 % -> 4-6 %. End to end no gain: filter
1.87 -> 1.94, 0.89 -> 1.08, 1.21 -> 1.34 % (within the spread of repeats, 0.14 %); adjuster 0.62 -> 0.51, 0.34 ->
0.36, 0.34 -> 0.35 %. Findings: the tracker already follows every 20 Hz image (`--step` only thins the output); the
short tracks are corners born far from the image centre (57 % of those born beyond 250 px last 2 frames or fewer);
removing the shared corner points hurts the adjuster (0.38 -> 0.58 %); cross-camera observations sit 0.3-0.6 px
along the epipolar line on all recordings (the camera-to-camera angle); re-acquisition by the tracker rarely works
beyond 1-2 s (it needs the estimator's pose and depth).

**Dormant points and the thinned window** (R_01 / R_02 / R_05; XM1 = XG1 + `PHDORM=300`, XL1 = XM1 + `KFTIER=4,3,3`):
filter XM1 0.72 / 1.86 / 1.04 %, XL1 0.84 / 1.78 / 1.05 %; adjuster from XM1 0.22 / 0.59 / 0.40 %, from XL1 0.28 /
0.53 / 0.52 %. Neither is better than XG1.

**Batch adjuster with both IMUs** (`VIBA_RUN.md`, tool `tools/viba_add_imu.py`), checked on R_01 from XB1: 0.25 %
(0.009 m) against 0.22 % (0.006 m) with imu-right alone; the left IMU's pose is estimated (left camera in left IMU
moves by 0.02-0.04 mm over the recording). Not yet run on the other recordings.

**Later on 2026-11-21: second seed, long recordings, what the gap to SLAM Dunk on them is.**

- Second seed of the extrinsics tree (tags XG2 / FA2 / FB2, filter): XG2 0.70 1.87 0.54 1.10 1.03 1.27 1.13, FA2 0.59 1.67
  0.57 0.79 0.79 1.11 1.19, FB2 0.61 1.66 0.58 0.66 0.78 0.87 0.99 % on R_01..R_07. Means over both seeds and seven
  recordings: XG 1.07 % (ATE 0.49 m), FA 0.95 % (0.40 m), FB 0.90 % (0.37 m). The tree with deformation modes is
  better on the first device, consistently; on the second device it is too tight (above).
- The long recordings do not revisit anything. Time within 3 m of a place seen more than 60 s earlier, from the
  ground truth: R_01 30 s, R_05 75 s, sequence_1_20 29 s, sequence_2_11 30 s; R_06, R_07, R_11_5cp, R_12_10cp,
  sequence_1_19, sequence_4_11: 0 s. The landmark map there re-acquires points 10-80 s old and nothing older (R_11:
  67 of 43000 landmark observations older than 80 s; sequence_1_19: none). So the ATE gap on them is not loop closure.
- Span of the points in the adjuster's input (last minus first observation): SLAM Dunk median 2.4 / 2.8 s (R_11 /
  sequence_1_19), ours (XG1) 0.6 / 0.7 s; share of observations on points spanning more than 30 s: 7.9 / 16.3 % against
  1.1 / 0.2 % (points: 1017 / 4808 against 548 / 292).
- R_11_5cp variants (filter | adjuster on top; `MAPORDER=1 MAPMAX=300000` in all but XG1; "far" = `MAPRHO=.002 MAPRS=5`):

  | | filter | adjuster |
  |---|---|---|
  | XG1 | 1.45 (0.42) | 0.98 (0.251) |
  | XO1 frozen map | 1.55 (0.545) | 0.97 (0.211) |
  | HC1 historical frames | 1.39 (0.423) | 0.99 (0.262) |
  | XP1 frozen map + far | 1.64 (0.899) | 0.96 (0.209) |
  | HE1 historical + far | 1.62 (0.840) | 0.97 (0.439) |
  | HF1 historical + far + `MAPAGE=30` | 1.61 (1.287) | 1.02 (0.341) |

  (SLAM Dunk batch 0.84 (0.146), adjuster from SLAM Dunk 0.89 (0.286).) Far landmarks give about 3100 points spanning
  more than 30 s, three times SLAM Dunk's count, make the filter worse and do not help the adjuster: the number of
  long-lived points is not what matters by itself. After the adjuster every variant is at the level of the adjuster
  started from SLAM Dunk on this recording.
- sequence_1_19: filter HC1 1.24 (1.69), XO1 1.25 (1.68), XG1 1.26 (1.81); adjuster from HC1 0.83 (0.750), from XG1 0.84
  (0.966); SLAM Dunk batch 0.79 (0.177). The ATE gap stays; historical frames are neutral without revisits, as expected.
- sequence_4_11 (low light, 1127 s, 1.05 km, first device): SLAM Dunk VIO 3.72 (8.14), batch 1.57 (0.317), adjuster from it
  1.60 (0.775); filter XG1 2.42 (3.84), adjuster from XG1 1.92 (3.58). XA1 diverged near frame 5400. Even SLAM Dunk batch
  has 3.5 % of scale scatter against this ground truth.

**Start-up: wrong initial attitude (found 2026-11-21, fixed for new tracks).** `klt_frontend.py` writes the initial
attitude from the mean accelerometer reading of the second before the start, in the body frame, without
compensating the rotation of the head during that second. LaMAria recordings start with the head turning at up to
2 rad/s: the direction is off by 9.2 deg on sequence_1_20 (14.1 deg for a start at 2.3 s), 5.9 deg on sequence_1_19,
3.9 deg for a start in mid-recording, 0.4-0.7 deg on R_05, R_12, sequence_4_11, against a prior of 1.7 deg (`TILT0=.03`).
`R/tools/init_att.py <raw dir> <tracks> <out>` recomputes it with every sample rotated into the start frame by the
integrated gyro, over [-1, +1] s; `tools/lamaria_track.sh` now applies it to the tracks it makes (`INITATT=0` keeps
the old behaviour; existing track files are unchanged, corrected copies are `<seq>rawYi2.txt`, `rawSi2`, `rawUi2`).
With it the one-camera configuration no longer diverges at the start of sequence_1_20 (0.55 % over the first
minute; XG 0.40 % as before). What it does not cure: two cameras without any cross-camera observation still fail
there, and a cold start in the middle of a recording while walking fails (`rawVi2` at 640 s of sequence_2_11).

**Sporadic divergence at control points.** sequence_2_11: XG1 goes wrong at about 700 s (velocity error grows from
frame ~6970) while XA1 survives; XA1 diverges on R_12_10cp (frame ~1800) and sequence_4_11 (frame ~5400). At 696-715 s
of sequence_2_11 the wearer bends over a control point: both cameras look at cobblestones, the wearer's legs and
feet and passers-by, the head turns at 1.5 rad/s on average (peaks above 3). Restarted from a saved state
(`START=<frame> STARTFILE=<run>`) at 6500 or 6900, both configurations pass that stretch; restarted exactly at 6800
all seven variants tried diverge. So the failure depends on the state the filter arrives with, not on the scene
alone, and there is no detection or recovery once it has happened. sequence_2_11 results: SLAM Dunk VIO 5.64 % (2.77 m),
batch 0.95 % (0.264 m), adjuster from it 1.01 % (0.273 m); filter XA1 2.21 % (3.36 m), adjuster from XA1 1.19 % (2.81 m).

**Where the long-recording gap is: slow drift.** After the adjuster, relative error over 5 / 30 / 120 s windows
(%, with rotation error and scale scatter of the 120 s windows, and ATE):

| | 5 s | 30 s | 120 s | rot 120 s | scale 120 s | ATE |
|---|---|---|---|---|---|---|
| sequence_1_19 SLAM Dunk batch | 0.79 | 0.53 | 0.37 | 0.25 deg | 0.24 % | 0.177 |
| sequence_1_19 from XG1 | 0.84 | 0.60 | 0.68 | 0.38 | 0.44 | 0.966 |
| sequence_1_19 from XO1 (`MAPORDER=1 MAPMAX=300000`) | 0.83 | 0.57 | 0.66 | 0.32 | 0.42 | 0.758 |
| sequence_1_19 from XP1 (XO1 + far landmarks `MAPRHO=.002 MAPRS=5`) | 0.81 | 0.57 | 0.58 | 0.34 | 0.32 | 0.627 |
| R_12_10cp SLAM Dunk batch | 1.02 | 0.79 | 0.53 | 0.26 | 0.32 | 0.509 |
| R_12_10cp from XG1 | 1.13 | 1.02 | 0.91 | 0.69 | 0.74 | 2.955 |
| R_12_10cp from XO1 | 1.03 | 0.82 | 0.67 | 0.47 | 0.59 | 2.066 |
| R_12_10cp from XP1 | 1.57 | 1.45 | 1.83 | 0.59 | 3.16 | 2.721 |

Level with SLAM Dunk over 5 s, twice its error over two minutes, in heading and in scale; SLAM Dunk's rotation error
stops growing after 30 s. The larger, oldest-first map helps a little on both; far landmarks help on sequence_1_19 and
spoil R_12_10cp (the filter's scale goes off). One run each.

**Correction (2026-11-21, later): "SLAM Dunk VIO" above was not open-loop, and the long recordings do have revisits.**
`frontend/work/vio.txt` of a SLAM Dunk run is overwritten by its loop-closure pose graph (`engine/loop_graph.py`)
whenever a loop edge is accepted; the VIO output proper is `frontend/frontend/vio_before_loops.txt`. Every "SLAM Dunk
VIO / open-loop VIO" number above this paragraph was computed from the loop-corrected file, except R_06 (no loop
edge). The run folders of R_01, R_02, R_04 are no longer on disk, so theirs cannot be redone. Open-loop values (5 s
error %, ATE m; was): R_03 2.54 (0.342; was 2.17 (0.150)), R_05 4.07 (0.948; 3.66 (0.587)), R_06 5.52 (3.479, unchanged),
R_11_5cp 9.68 (4.85; 9.75 (7.29)), R_12_10cp 5.30 (5.92; 5.05 (6.27)), sequence_1_19 3.11 (3.07; 3.32 (2.21)),
sequence_1_20 2.92 (4.94; 3.30 (4.72)), sequence_4_11 3.70 (7.72; 3.72 (8.14)), sequence_2_11 5.55 (7.82; 5.64 (2.77)).
`~/vio_ref/viba_ref/out/<seq>/slamdunk_vio.txt` and `R/out/cmp/lamaria/<seq>_slamdunk_vio.txt` now hold the open-loop
trajectory (the old copies are `..._loops.txt`); `scripts/slamdunk_common.py` picks the right file.

Accepted loop edges (PnP-verified, frames more than 30 s apart) per SLAM Dunk run: R_03 47, R_05 28, R_06 0, R_11_5cp 19,
R_12_10cp 43, sequence_1_19 69, sequence_1_20 82, sequence_4_11 6, sequence_2_11 76. Points of its adjuster input
re-observed after more than 30 s (count; median gap; median distance between the two camera positions): R_03 2772,
37 s, 0.8 m; R_05 1107, 128 s, 2.5 m; R_06 none; R_11_5cp 264, 46 s, 1.7 m; R_12_10cp 1215, 37 s, 0.7 m; sequence_1_19
816, 33 s, 1.9 m; sequence_1_20 1613, 66 s, 2.6 m; sequence_4_11 253, 35 s, 2.2 m; sequence_2_11 1716, 46 s, 2.2 m.
So the statement above that R_11_5cp, R_12_10cp, sequence_1_19 and sequence_4_11 have no revisits is wrong: it used a
60 s threshold, and these recordings return to the same spot after 30-75 s (maximum gaps 62-98 s), at the control
points. Only R_06 (and probably R_07) has none.

**How SLAM Dunk's front end works (source read 2026-11-21, `~/vio_ref/slam_dunk/src/slam_dunk/engine`).**
- VIO (`native/main.cpp`): Basalt's square-root keypoint VIO, unchanged except that a landmark may be hosted in
  either camera. Window 3 states + 10 keyframes, 4 iterations, pixel sigma 0.5, Huber 1. Tracks: OpenCV pyramidal KLT
  per camera (21 px window, 3 levels), start position predicted from the gyro, forward-backward check 0.6 px, 160
  corners per camera at 23 px spacing, detection at half resolution with sub-pixel refinement. Track ids are separate
  per camera: no stereo association, i.e. two monocular cameras and an IMU. Pixels pass through a look-up table to an
  ideal equidistant camera. Frames are subsampled to at most 12000 (10 Hz on the 20-minute recordings).
- Initialisation: none beyond Basalt's. At the first image: attitude from one accelerometer sample, zero velocity,
  zero biases, prior weights 1e8 (position, yaw), 10 (accelerometer bias), 100 (gyro bias). No delay.
  `startup_recovery.py` judges the finished run (99 % of the frames have a state, 99th percentile of speed below
  50 m/s) and otherwise re-runs the whole recording starting 1 s later, then 5 s later, then at the full frame rate.
  All LaMAria runs passed at the first attempt.
- Long tracks come from the second stage (`sift_tracks.py`), not from the VIO: RootSIFT (900 per image) on keyframes
  every max(0.6 s, duration/1500), matched between same-camera keyframes at lags 1, 2, 4, 8, 16, 32 (up to 20-25 s
  apart), left-right, and to keyframes within 25 m of the VIO position seen more than 30 s earlier; mutual nearest
  neighbour, ratio 0.78, essential-matrix RANSAC per pair, tracks by union-find. Loop pairs additionally pass a PnP
  check and feed a pose graph that corrects the VIO trajectory before the batch adjustment.

## 2026-11-21 (afternoon): shared modes of the landmarks of a historical frame; uncertain landmarks; memory guard

**Memory guard.** Two batches exhausted the 32 GB (global out-of-memory kills at 12:56 and 14:38, session lost both
times). Cause: with `HISTLM=2` the per-point calibration blocks of the prior linearization covered the whole hub tail
(nc x hub size per point, 5-7 GB per run with ~450 tail variables); fixed (calibration entries only). Safeguards:
`R/tools/memguard.sh` (systemd user slice `viojobs.slice`, total limit half the RAM, no swap, `oom_score_adj` 1000),
`ulimit -v` per estimator in `run_lamaria.sh` (`MEMCAP`, default 5000 MB), parallel count limited by available memory
in `tools/lamq.sh` (`MEMJOB`), one build at a time in `build.sh`. Job files now live in `R/out/jobs/` (the scratchpad
is cleared by a reboot). Nine runs together: 4.3 GB, largest 0.87 GB.

**Shared modes** (`HISTLM=1 HISTDBG=1`, binary `fast_m5`, tags CA1 = frames every 3 s as before, CB1 = a frame at every
head change `HISTGAP=1 HISTMIN=5`; first 2500 frames; `tools/histclass.py`). Points whose track ended are held as
points until the head becomes a historical frame; then each has a conditional given the hub, R df + Y du = noise, and
what the points of the frame share is Y du. With the frame's pose kept, the modes are the principal directions of the
rest of the hub (posterior, window included) weighted by the points' coupling; eigenvalue = (collective shift at one
sigma)^2 in units of the points' own noise. Medians over the frames, CA1:

| | R_01 | R_05 | sequence_1_20 | R_12_10cp |
|---|---|---|---|---|
| landmarks per frame | 719 | 662 | 838 | 525 |
| mode 1: eigenvalue, share of the shared variance | 385, 0.59 | 928, 0.74 | 303, 0.63 | 7564, 0.76 |
| mode 1 explained by a scale change / translation / rotation of the set | 0.97 / 0.88 / 0.23 | 0.99 / 0.87 / 0.11 | 0.98 / 0.87 / 0.14 | 0.99 / 0.83 / 0.13 |
| mode 1 at one sigma: depth, shift | 0.03 %, 2.4 mm | 0.06 %, 3.9 mm | 0.03 %, 2.2 mm | 0.08 %, 8.5 mm |
| mode 1 known from v / ba / bg / calibration / other historical poses | 0.46 / 0.10 / 0.00 / 0.03 / 0.94 | 0.57 / 0.08 / 0.00 / 0.01 / 0.97 | 0.55 / 0.06 / 0.00 / 0.02 / 0.95 | 0.72 / 0.11 / 0.00 / 0.01 / 0.97 |
| modes 2, 3: eigenvalues, shares | 76, 41; 0.16, 0.08 | 152, 79; 0.11, 0.06 | 80, 44; 0.15, 0.07 | 1982, 435; 0.14, 0.06 |
| modes 2, 3 explained by a translation | 0.84, 0.71 | 0.85, 0.72 | 0.84, 0.78 | 0.83, 0.82 |
| modes 2, 3 at one sigma: shift | 1.4, 1.8 mm | 2.4, 2.5 mm | 1.4, 1.3 mm | 5.8, 4.4 mm |
| modes 2, 3 known from v / other historical poses | 0.19, 0.15 / 0.87, 0.78 | 0.19, 0.17 / 0.91, 0.76 | 0.17, 0.15 / 0.84, 0.74 | 0.39, 0.34 / 0.91, 0.84 |
| modes 4-6: shares, kind | 0.04, 0.02, 0.01, deformation | 0.03, 0.01, 0.01 | 0.04, 0.02, 0.01 | 0.02, 0.01, 0.00 |
| six modes together | 0.93 | 0.96 | 0.91 | 0.96 |

- Mode 1 is the scale of the local map (the points and the path from where they were seen to the frame that holds
  them); modes 2 and 3 are sideways translations of the point set; no mode is a rotation or a bend, the gyro bias
  explains nothing (0.00 in every mode of every recording), the accelerometer bias 3-13 %, the camera rotations 0-3 %.
- With a frame at every head change (CB1) the scale mode is gone (0-1 % of the shared variance), what is left are
  translations of 1.3-4 mm with eigenvalues 3-10 (48-90 landmarks per frame), known to 0.99-1.00 from the other
  historical poses. So what the landmarks of a frame share is the position of the frame relative to its neighbours.
- Caveat: the amplitudes are the filter's own (scale 0.03-0.08 % at one sigma, where the measured scale scatter of
  the output is 0.4-0.7 % over two minutes): the structure is informative, the size is probably too small.

**Uncertain landmarks** (`HISTLM=2`, first run only: R_01, `HISTK=6`, tag MB1): 0.69 % (ATE 0.049 m, end drift 0.020 m)
against 0.67 % (0.046, 0.015) with frozen landmarks (HC1). 1.46 s per frame under load (2.4 times the HISTLM=1 run next
to it); 61 % of the matches refused by the cap of 120 active landmarks; mean noise inflation of a landmark by the
dropped shared part 1.83 (more than the share of the six modes suggests: not understood yet). Not validated further.

**Shape of the shared modes in the points' own coordinates** (`HISTLIFT` lines, binary `fast_m6`, tag CL1, frames
300-1000 of R_01, R_05, R_12_10cp, 21-25 historical frames each; share of a mode explained by each model, medians):

| mode | scale | translation | rigid (translation + rotation) | inverse-depth shift linear in the direction ("bend") | rigid + bend |
|---|---|---|---|---|---|
| 1 | 0.98-0.99 | 0.86-0.91 | 0.88-0.92 | 0.71-0.87 | 0.96 |
| 2 | 0.00 | 0.84-0.89 | 0.90-0.93 | 0.02-0.05 | 0.93-0.95 |
| 3 | 0.00 | 0.65-0.86 | 0.79-0.90 | 0.08-0.15 | 0.88-0.92 |
| 4 | 0.00 | 0.08-0.26 | 0.24-0.42 | 0.11-0.15 | 0.68-0.78 |
| 5, 6 | 0.00 | 0.03-0.08 | 0.12-0.46 | 0.04-0.14 | 0.32-0.52 |

Modes 2 and 3 move the whole set rigidly (near and far points by the same distance, points above and below with the
rest). The bend pattern (inverse depth shifted by the same amount for near and far points, opposite on opposite sides,
what a wrong rotation between the views that triangulated the points gives) is mode 4: it adds 0.3-0.5 to what a rigid
motion explains there, 2-4 % of the shared variance, eigenvalue 20-150, known 0.81-0.86 from the latents, 0.35-0.39
from the other historical poses, 0.00 from the gyro bias.

Keyframes (`KF=3`, all LaMAria runs): 25-34 % of the frames are keyframes (R_01 368 of 1446, R_05 1049 of 3077,
sequence_1_20 3414 of 10128). A non-keyframe that leaves the three newest frames is dropped (`dropFrame`): its IMU
interval is merged into the next frame's, its observations are discarded, nothing of them enters the prior.

The "noise inflation 1.83" of the first `HISTLM=2` run mixed two things and divided by the wrong count (the sum ran
over the landmarks at their freeze and over all landmarks of both frames at every merge, the count over the frozen and
the moved ones). With no modes kept it reads 2.12 (R_01) and 2.42 (R_05). The statistic is now separate for the freeze
and the merge (next runs).

**Uncertain landmarks, evaluation** (2026-11-21 evening; binary `fast_m5`, one run each, job file
`R/out/jobs/calMC.txt`). Base B = XG + `CAL=r0r1 CALROT1=.3 HIST=1 MAPORDER=1 MAPMAX=300000`. XG1: world-fixed map,
no historical frames; HC1: landmarks frozen in historical frames; MA1 = B + `HISTLM=2 HISTK=0`; MB1 = `HISTK=6`;
MC1 = MB1 + `HISTQP=0 HISTQR=0` (no drift noise on the ties between historical poses); MD1 = MB1 + `HISTACT=300`.
Error per 5 s window in %, (ATE m; end drift m):

| | R_01 | R_03 | R_05 | mean % (ATE) | s per frame, R_01 / R_03 / R_05 |
|---|---|---|---|---|---|
| XG1 world-fixed map | 0.67 (0.047; 0.013) | 0.59 (0.030; 0.028) | 0.89 (0.238; 0.509) | 0.72 (0.105) | 0.40 / 0.79 / 0.33 |
| HC1 frozen in frames | 0.67 (0.046; 0.015) | 0.44 (0.023; 0.038) | 1.08 (0.394; 0.401) | 0.73 (0.154) | 0.79 / 1.03 / 0.64 |
| MA1 uncertain, no modes | 0.70 (0.047; 0.018) | 0.44 (0.027; 0.049) | 0.97 (0.340; 0.680) | 0.70 (0.138) | 1.56 / 3.40 / 1.20 |
| MB1 six modes | 0.69 (0.049; 0.020) | 0.51 (0.031; 0.053) | 1.13 (0.315; 0.241) | 0.78 (0.132) | 1.46 / 4.00 / 1.60 |
| MC1 six modes, no drift noise | 0.73 (0.053; 0.020) | 0.53 (0.031; 0.053) | 1.08 (0.325; 0.614) | 0.78 (0.136) | 2.03 / 3.97 / 1.59 |
| MD1 six modes, cap 300 | 0.81 (0.052; 0.017) | 0.45 (0.027; 0.041) | 0.90 (0.261; 0.433) | 0.72 (0.113) | 4.69 / 6.62 / 1.90 |

(Times with nine runs in parallel on one thread each.) Two runs of one configuration differ by 0.1-0.15 %, so no row
differs from another: neither the frames, nor the landmarks' own uncertainty, nor the shared modes, nor more active
landmarks change the accuracy on these three recordings, at two to twelve times the cost of the world-fixed map.
Counts, MB1 / MD1: activations 2050 / 5051 (R_01), 5563 / 11562 (R_03), 4554 / 5668 (R_05); accepted map matches
47k / 85k, 36k / 69k, 26k / 50k; matches refused by the cap 73k / 33k, 55k / 19k, 18k / 8k. Mean squared whitened
residual of the accepted matches (2 for an exact model): 1.0 on R_01, 1.6-1.9 on R_03 and R_05 (1.3-1.6 with the cap
of 300): the predicted uncertainty of a match is not too small anywhere. Largest memory of a run 1.7 GB.

### 2026-11-21 (evening): track life against SLAM Dunk's front end; the filter's tilt against the batch; oracle biases

**Track life, like for like** (`R/tools/sdtracks.py <slam dunk run dir>` on `frontend/frontend/tracks.bin` = every
observation its optical-flow tracker hands to the VIO, and on `tracks_ba.bin` = the SIFT tracks of its second stage;
`R/tools/obstracks.py <run.obs>` on our `OBSLOG`, XG1). Life = last minus first observation; "weighted" = mean over
observations of the life of their track:

| | mean / median / weighted (s) | tracks living >= 2 s / 5 s | observations on tracks >= 2 s / 5 s / 10 s |
|---|---|---|---|
| SLAM Dunk VIO tracks (KLT), R_03 / R_05 / R_11 / seq_1_19 | 0.41 / 0.05 / 1.93, 0.39 / 0.05 / 2.28, 0.48 / 0.05 / 3.04, 0.46 / 0.10 / 2.30 | 4-6 % / 0-1 % | 32-45 % / 8-19 % / 2-6 % |
| ours, corners + photometric, R_03 / R_05 / R_11 / seq_1_19 | 0.32 / 0.10 / 1.01, 0.58 / 0.20 / 1.93, 0.61 / 0.20 / 2.09, 0.61 / 0.20 / 1.90 | 2-8 % / 0-2 % | 13-31 % / 2-12 % / 0-4 % |
| ours with the re-observed landmarks | weighted 8.2, 8.0, 3.3, 2.4 | 6-9 % / 2-5 % | 25-34 % / 12-17 % / 4-16 % |
| SLAM Dunk second stage (SIFT), same four | 9.6 / 1.2 / 17.8, 7.2 / 1.8 / 19.3, 6.9 / 3.0 / 15.3, 6.7 / 2.8 / 16.7 | 38-59 % / 20-35 % | 61-83 % / 45-63 % / 31-48 % |

The "median 2.4 / 2.8 s" quoted above for SLAM Dunk is its second stage (the adjuster's input), not its VIO: the VIO's
own tracks are as short as ours (half of them a single frame interval; it runs at 20 Hz on the R recordings, 10 Hz on
the long ones, 270 observations per frame against our 700 per kept frame), and its open-loop error is 2.5-5.5 %. The
long tracks come from matching SIFT descriptors between keyframes at lags 1, 2, 4, ... 32 (up to 20-25 s), left-right,
and to old keyframes nearby. Why our photometric tracks end (camera 0; count, mean age in frames at 10 Hz):
R_05 off image 48 % (7.9), gate 20 % (9.6), template match 17 % (6.4), moved 9 % (5.9), projection 5 % (28);
R_03 off image 35 % (5.5), template match 30 % (2.8), moved 18 % (2.7), gate 12 % (9.0).

**The filter's tilt against the batch** (`R/tools/biasvsbatch.py <run.txt> <batch out dir>`, per 5 s window of the
batch, after 60 s; XG1). The accelerometer bias of the filter differs from the batch's (`ba_eff`) in the two
horizontal body axes only, and the difference is the compensation of a difference in the direction of gravity:
correlation of (bias difference) with (tilt difference x g) -0.87 / -0.80 (R_05), -0.97 / -0.98 (R_02), -0.70 / -0.87
(R_06), slope -0.8 to -1.0. Size: tilt 0.7 mrad rms about a mean of 0.7 mrad (R_05, R_06); on R_02 a tilt error fixed
in the world of 3.2 mrad for the whole recording. The batch's bias is smooth (x and y within 1 mm/s2, z the warm-up).

**Oracle** (`R/tools/oraclebias.py`: the batch's bias curve removed from the IMU samples, tracks `rawOB`; with
`--mat` also its scale / axis matrices as offsets from factory, tracks `rawOM`). XG configuration; OA1 free biases,
OB1 both pinned (`BA0=.001 BG0=.00005 BAW=2e-5 BGW=1e-6`), OC1 accelerometer pinned, OD1 gyro pinned, OE1 matrices +
pinned, OF1 matrices + free. Error per 5 s window % (ATE m), one run each:

| | XG1 | OA1 | OB1 | OC1 | OD1 | OE1 | OF1 | batch on XG1 |
|---|---|---|---|---|---|---|---|---|
| R_02 | 1.87 (0.829) | 1.72 (0.774) | 1.42 (0.585) | 1.37 (0.586) | 1.72 (0.795) | 1.45 (0.598) | 1.52 (0.713) | 0.62 (0.231) |
| R_05 | 0.89 (0.238) | 1.05 (0.352) | 0.85 (0.218) | 1.00 (0.284) | 1.11 (0.297) | 0.86 (0.205) | 1.03 (0.493) | 0.34 (0.077) |
| R_04 | 1.07 (0.602) | 1.14 (0.586) | 1.09 (0.608) | 1.15 (0.652) | 1.08 (0.582) | 0.90 (0.465) | 0.91 (0.491) | 0.35 (0.146) |
| R_06 | 1.21 (0.861) | 1.14 (0.943) | 1.23 (1.121) | 1.09 (0.799) | 1.17 (0.822) | 0.78 (0.643) | 0.84 (1.025) | 0.34 (0.512) |
| mean | 1.26 | 1.26 | 1.15 | 1.15 | 1.27 | 1.00 | 1.08 | 0.41 |

Knowing the accelerometer bias takes a quarter off R_02 and nothing off the other three; the batch's scale / axis
matrices take 15-35 % off R_04 and R_06 (with the biases free or pinned) and nothing off R_02 and R_05. Together a
fifth of the error on average, where the batch on the same observations is three times better. With the bias pinned
the filter is still 1 % longer than the batch on R_02 over the whole recording, and its tilt still 0.4-0.8 mrad off.
Parked (user, 2026-11-21): other parts are worse.

**What track length is worth** (2026-11-21 night). Batch adjuster on our observations (XG1 input) with every point cut
into pieces spanning at most T (`~/vio_ref/viba_ref/scripts/make_obs_variant.py ... maxspan T`, script
`R/out/jobs/runSpan.sh`), and with the tracks of SLAM Dunk's second stage added on our frames (`R/tools/sdmerge.py`,
`R/out/jobs/runSD.sh`, tag XGS1, 1.1 px). Error per 5 s window % (ATE m):

| max span | R_01 | R_02 | R_03 | R_04 | R_05 | R_06 | mean % |
|---|---|---|---|---|---|---|---|
| 0.3 s | 0.91 (0.394) | 1.03 (0.308) | 0.30 (0.052) | 0.76 (0.244) | 0.87 (0.344) | 0.70 (0.542) | 0.76 |
| 0.5 s | 0.58 (0.279) | 0.83 (0.301) | 0.23 (0.022) | 0.56 (0.159) | 0.77 (0.402) | 0.48 (0.467) | 0.58 |
| 1 s | 0.38 (0.066) | (1.79: stopped after 14 s at a poor solution) | 0.20 (0.019) | 0.46 (0.151) | 0.60 (0.303) | 0.40 (0.458) | 0.41 (five) |
| 2 s | 0.36 (0.063) | 0.61 (0.223) | 0.18 (0.018) | 0.41 (0.148) | 0.53 (0.269) | 0.37 (0.431) | 0.41 |
| 5 s | 0.35 (0.040) | 0.53 (0.186) | 0.17 (0.016) | 0.37 (0.138) | 0.47 (0.232) | 0.35 (0.449) | 0.37 |
| uncut (with the re-observed landmarks) | 0.23 (0.006) | 0.62 (0.231) | 0.17 (0.008) | 0.35 (0.146) | 0.34 (0.077) | 0.34 (0.512) | 0.34 |
| uncut + SLAM Dunk's SIFT tracks | 0.21 (0.005) | 0.63 (0.234) | 0.16 (0.008) | 0.39 (0.148) | 0.34 (0.084) | 0.34 (0.520) | 0.35 |
| the filter (XG1) on the same observations | 0.67 (0.047) | 1.87 (0.829) | 0.59 (0.030) | 1.07 (0.602) | 0.89 (0.238) | 1.21 (0.861) | 1.05 |

In the batch, tracks are worth a factor of two between 0.3 s and 1-2 s, little after that per window, and the
re-observations after more than 5 s are what brings the ATE down where places are revisited (R_01, R_03, R_05).
SLAM Dunk's long tracks add nothing to ours. The batch with tracks of 0.3 s is better than the filter with all of them.

The filter with the life of the photometric points limited (`PHAGE=n` frames; XG without the map, tags LG0 / LG20 /
LG10 / LG5 / LG3; the corners, a sixth of the observations, are not limited):

| | no limit | 2 s | 1 s | 0.5 s | 0.3 s |
|---|---|---|---|---|---|
| R_01 | 0.63 (0.066) | 0.65 (0.074) | 0.65 (0.103) | 0.68 (0.133) | 0.63 (0.107) |
| R_03 | 0.55 (0.071) | 0.55 (0.061) | 0.55 (0.062) | 0.66 (0.072) | 0.71 (0.089) |
| R_05 | 0.90 (0.458) | 1.04 (0.697) | 1.16 (0.605) | 1.27 (0.796) | 1.39 (0.970) |

On R_01 the filter's error per window does not depend on the track length at all (the batch goes from 0.91 to 0.23),
on R_03 not beyond 1 s, on R_05 it does (1.39 to 0.90) but stays at 1.9 times the batch at every length. The filter
gets little out of an observation once the frame it was made in has left the window (7 keyframes + 3 frames,
1-2.5 s).

Other results of the day: (a) the split inflation statistic (`fast_m7`): with six modes kept 1.02 at the freeze and
1.02-1.08 at a merge (R_01, R_05), with none 1.81 and 1.28 - the "1.83" above was the mixed count; (b) default
behaviour after the tail refactoring: XG (no historical frames) identical output to `fast_h2` on 700 frames of R_01;
with `HIST=1` identical until the first historical frame, then 6e-11 m apart (column order of the prior), 3.5 cm after
62 s - the same counts of frames, landmarks and matches: this is how fast a rounding difference grows in this
estimator.

**20 Hz with the present configuration** (XG on the existing every-frame tracks `rawH2`, tag HG1, one run each;
10 Hz XG1 after the slash): R_01 0.98 (0.060) / 0.67 (0.047), R_02 0.97 (0.374) / 1.87 (0.829), R_03 0.79 (0.048) /
0.59 (0.030), R_04 1.01 (0.785) / 1.07 (0.602); mean 0.94 / 1.05 %. Not uniformly worse any more (the corners-only test
of 2026-11-20 was): R_02 halves, R_01 and R_03 lose a third. Nothing was adapted to the rate (window of 7 keyframes
+ 3 frames, a keyframe at the latest every 10 frames = 0.5 s instead of 1 s, noise per observation unchanged).

## 2026-11-22: the benchmark's own score on results we have

Official code (https://github.com/cvg/lamaria, unmodified, commit 238b6ca) in `~/vio_ref/lamaria_official/src`, its
environment in `~/vio_ref/lamaria_official/venv` (pycolmap 3.13.0.dev0 from the benchmark's wheel, pyceres 2.6,
evo 1.31.1; projectaria_tools through a `.pth` to `~/vio_ref/aria_venv`). Control points of the training
recordings: the benchmark's public ground truth (`ground_truth/sparse/<seq>.json`). Wrapper:
`R/tools/lamaria_score.py <seq> <label>=<trajectory> ... [--fill]` (converts our files to the benchmark's format,
calls `evaluate_wrt_control_points`, `evaluate_wrt_pgt` and the benchmark's ATE); job `R/out/jobs/score.sh`, per-run
logs in `R/out/lamaria_score/`. Nothing was re-estimated.

- **Score of a sequence**: every surveyed tag is triangulated from its detections with the estimated poses, a
  similarity transform to the surveyed coordinates is fitted, the horizontal error of each tag gives 0-20 points
  (5 cm 20, 20 cm 18, 50 cm 15, 1 m 12, 2 m 8, 5 m 4, 10 m 0, linear in between); score = mean over the tags / 20.
- **Leaderboard**: one score per challenge (Short, Medium, Long, Low light, Moving platform), which is the plain mean
  of the per-sequence scores (checked on 2026-11-22 against the per-sequence pages of all five challenges: equal
  within display rounding for every method). No weighting, no overall number. A method is ranked in a challenge only
  with all its sequences.
- The pose recall counts every keyframe of the pseudo ground truth, and those lie on the 20 Hz image grid: a 10 Hz
  trajectory is capped near 50 %. `--fill` (used below) interpolates a pose for every image; the score itself does not
  change with it (sequence_1_19 XG1: 70.2 both ways).
- Check of the pipeline: the pseudo ground truth of sequence_1_19 as poses of imu-right scores 100.0; the file as
  distributed, passed as IMU poses, 69.9 (its poses are in the device frame, as found before; the benchmark's
  ATE on these recordings therefore has a floor of about 0.13 m for an IMU trajectory).

Score in % (the benchmark's ATE in m); filter XG1 = one run each, causal output at 10 Hz:

| | SLAM Dunk batch | VI-BA on its input | filter XG1 | VI-BA on XG1's observations | SLAM Dunk VIO + loop pose graph | SLAM Dunk VIO, open loop |
|---|---|---|---|---|---|---|
| sequence_1_19 (short, 14 tags) | 94.5 (0.222) | 94.0 (0.217) | 70.2 (0.833) | 73.1 (0.685) | 48.5 (2.183) | 44.2 (2.997) |
| sequence_1_20 (short, 13) | 91.1 (0.242) | 90.9 (0.229) | 84.4 (0.394) | 86.5 (0.360) | 33.8 (4.007) | 34.1 (3.717) |
| sequence_2_11 (medium, 17) | 95.0 (0.214) | 91.3 (0.266) | 60.6 (68.1, diverged at 700 s) | 55.7 (68.0) | 49.2 (2.610) | 19.0 (7.276) |
| sequence_4_11 (low light, 15) | 93.6 (0.279) | 92.4 (0.278) | 42.7 (3.585) | 43.8 (3.283) | 21.4 (7.930) | 25.7 (7.629) |
| R_11_5cp (5) | 97.0 (0.188) | 94.5 (0.203) | 93.5 (0.337) | 95.5 (0.236) | 44.5 (2.692) | 45.3 (2.677) |
| R_12_10cp (10) | 82.1 (0.475) | 79.9 (0.503) | 32.9 (3.435) | 39.3 (2.834) | 32.9 (4.090) | 24.7 (5.716) |
| mean, four additional-set sequences | 93.6 | 92.2 | 64.5 | 64.8 | 38.2 | 30.8 |
| mean, all six | 92.2 | 90.5 | 64.1 | 65.7 | 38.4 | 32.2 |

Other filter tags (score of the filter / of VI-BA on its observations): sequence_1_19 HC1 75.2 / 80.1, XO1 74.4 /
79.3, XP1 76.2 / 83.4, XA1 66.9 / 69.3; R_11_5cp HC1 90.4 / 92.2, XO1 82.4 / 94.7, XP1 94.6 / 97.7, XA1 88.4 / 97.0;
R_12_10cp XO1 40.6 / 48.6, XP1 53.1 / 50.3; sequence_2_11 XA1 37.4 / 40.1; sequence_4_11 XA1 37.6 / 38.3 (diverged);
XA1 on sequence_1_20 and R_12_10cp diverged early: the control-point evaluation fails (fewer than three tags with
height triangulated). Pose recall at 5 m of XG1: 100, 100, 61.0, 94.4, 100, 92.9 %.

Reading: on these 8-20 min recordings the score is set by the drift accumulated between the tags. Batch adjustment
of the filter's own observations barely changes it (64.5 to 64.8), while on SLAM Dunk's input the same adjuster gives
92: what is missing in ours is not the estimator but the observations that tie distant times together (its SIFT
matches between keyframes far apart and loop closures). Its VIO alone scores 31, with its loop-closure pose graph 38.
(Corrected the same day: the column first labelled "open-loop VIO" was `frontend/work/vio.txt`, the loop-corrected
file; the open-loop one is `frontend/frontend/vio_before_loops.txt`. Report with the commands: `LAMARIA_REPORT.md`,
all-in-one script `R/tools/lamaria_score_all.sh`.)
