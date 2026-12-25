# UZH-FPV and flight recordings: what they added to the estimator

The first version of this folder (baseline n.1) runs on TUM-VI and on LaMAria. This work took the estimator to two kinds of
recording it had not seen: a racing quadrotor (the UZH-FPV data set, outdoors and in a hall) and a survey drone
looking down at ground 40 to 100 m away (the FGI Masala data set). This page says what was added to
n.1 (section 1), what the good results needed (section 2), every result obtained, per data set (section 3),
the commands that give them again (section 4), which data sets and recordings were left out and why (section 5),
and what is open (section 6). The detail of the UZH-FPV work is in [uzhfpv.md](uzhfpv.md) and
[uzhfpv_changes.md](uzhfpv_changes.md); the flight recordings are documented on this page only.

All runs were made between 2026-12-01 and 2026-12-24 on one 4-core machine with 8 GB, without a GPU, without the
VRS library and without a LaMAria recording.

| data set | recordings | result | to compare with |
|---|---|---|---|
| UZH-FPV | the sixteen sequences with public ground truth | 0.445 % translation, 0.0154 deg/m rotation (the leader board's measure, causal) | leader board of 2026-12-01, on its own six sequences: first 0.375 % / 0.017 deg/m, second 0.457 % / 0.018 deg/m |
| FGI Masala | three flights, 40, 60 and 100 m above the ground at 4 m/s | position error (ATE) 0.92, 0.97 and 1.70 m over 716, 972 and 1054 m | the data set's paper, VINS-Fusion stereo with IMU: 4.64, 2.19 and 9.54 m |

## 1. What was added to baseline n.1

| part | what it adds |
|---|---|
| `srif-eval fpv` | the leader board's relative error, checked against `rpg_trajectory_evaluation` |
| `BAWZ` | a random walk of its own for the accelerometer bias along the sensor's z axis: the one change of the filter's model |
| `PHMASK` | the vehicle's own frame in the images of the photometric front end |
| `srif-track` | stereo self-calibration (`--xcal`, `--xcal-live`), masks of the vehicle (`mask`, `--mask`), `--xepi` |
| UZH-FPV scripts | download and conversion, tracks, the profile `profiles/uzhfpv.env`, the evaluation end to end |
| UZH-FPV reports | [uzhfpv.md](uzhfpv.md), [uzhfpv_changes.md](uzhfpv_changes.md), READMEs |
| causal default | the preparation of the tracks takes nothing from later than the frame at hand |
| flight recordings | a sequence kind `flight` in `tracks.sh` and `run.sh`, the converter of the Masala bags, the time offset from the tracks, `srif-eval ate --gap` |
| flight recordings, second part | the converter writes the inertial noise setting and the unit's own attitude; `get_masala.sh`, `eval_masala.sh`; this page |
| `VERGCOV`, `W1` | a diagnostic and an experiment switch of the scale analysis of section 3.2, both off unless set |

- Everything is behind options that only a UZH-FPV sequence or a flight recording sets. With them unset the new
  code is not reached: TUM-VI room1 gave the same tracks file and the same trajectory byte for byte before
  and after, and the regression suite gives its stored references (section 3.3).
- The estimator itself changed in one place, the process noise of the accelerometer bias (`BAWZ`, 35 lines). The
  states, the factors, the marginalisation, the solver and the photometric alignment are those of n.1.
- The flight recordings needed no code in the estimator: a converter, a sequence kind in the scripts, a few
  settings per recording and an option of the scoring tool.
- The baselines after n.1 (consider states, the start fixes, the restart rules, the backward smoother, the bridge) are
  switched on by the Aria profile only; the results here are the same to the last digit with them in the code
  (sections 3.4 and 3.5).

## 2. What the good results needed

### UZH-FPV

As distributed (`run.sh`'s settings, the data set's noise file and Kalibr's stereo chain) outdoor_forward_1
has 3.39 % over its flight. The first four rows are steps on that sequence, each on top of the one before; the
last row is over all sixteen sequences.

| change | kind | what it bought |
|---|---|---|
| the inertial noise at the sensor's level (`NA=0.03 NG=0.004`): the data set's file is 30 and 250 times above it | setting | 3.39 % to 0.77 % |
| the second camera's rotation refitted from the images (`--xcal`, `--xcal-live`): the rigs are 5 to 9 mrad off Kalibr's | tracker, 611 lines | 0.77 % to 0.62 % |
| stiffer bias walks and a tighter first accelerometer bias (`BAW=2e-4 BGW=1e-5 BA0=0.03`) | settings | 0.12 points in three steps (to 0.576 %, to 0.508 %, to 0.492 %) |
| masks of the drone's own frame, 9.6 % of the left image outdoors (`srif-track mask`, `--mask`, `PHMASK`) | tracker 399 lines, estimator about 170 | 0.576 % to 0.563 % |
| the principal points as states (`CAL=..i0i1 CALINT=2,3`) and a walk of its own for the vertical accelerometer bias (`BAWZ=1e-2`) | setting, and 35 lines in the filter | all sixteen: 0.534 % to 0.448 %, rotation 0.0201 to 0.0154 deg/m |

- The last row is for the indoor 45 degree rig (0.588 % to 0.376 %); the indoor forward rig loses a little with it
  (0.504 % to 0.535 %).
- **Causal.** The masks and the stereo rotation are found while the recording runs and a run starts 1.2 s after
  the first image: 0.445 % against 0.448 % with all of it found from the whole recording first (`CAUSAL=0`).
- **Without a figure of their own:** the image circle of this lens (330 px), every image a frame (30 Hz), Kalibr's
  camera-to-IMU time shift, the score taken on the camera's clock like the ground truth, the measure itself
  (`srif-eval fpv`, 411 lines), and the scripts.

### Flight recordings (FGI Masala)

- **Clocks.** The stamps in the bags are the host's times of arrival: the inertial samples come in bursts up to
  46 ms late, the images 1.5 ms late in the median and up to 13 ms. The cameras are triggered every 6.25 sample
  periods exactly, so the converter gives both sensors the regular clock under their stamps.
- **Time offset.** The images are taken 18 ms before their stamp on that clock: 17.9, 18.3 and 18.2 ms on the three
  recordings, the same within 0.3 ms over the parts of a recording (`tools/flight_td.py`, from the tracks against
  the gyroscope).
- **Camera model.** The calibration is pinhole with radial-tangential distortion; the tracker and the estimator
  have the Kannala-Brandt model, so each camera is refitted to it (0.10 and 0.04 px rms over the image).
- **Start in the air.** A recording begins in flight. The first frame is at the first ground-truth pose, the
  attitude comes from the accelerometer of the second before, and the estimator's start alignment finds the
  velocity.
- **The inertial noise at the sensor's level** (`NA=0.1 NG=0.1`). The data set's `imu.yaml` has white noise 16
  times the sensor's. With it the images decide scale and attitude: on the 60 m flight one camera alone comes out
  6.9 % short in path length, 3.9 % at 0.3 times the file's noise and 1.2 % at 0.1, and with the camera-to-IMU
  rotation a state that rotation runs away against the accelerometer bias (section 3.2).
- **The cameras' rotations as states, not their positions** (`CAL=r0r1`). The far scene does not hold the
  positions: with them free the stereo baseline drifts by centimetres and the scale sags 4 % over a flight.
- **Scoring.** The ground truth has a pose for every third or fifth image, so `srif-eval ate` got `--gap <s>`
  (poses up to 1 s apart are not a gap). Its orientation convention is unclear, so positions only are scored.

Tracking was never the difficulty: corners and photometric points follow the ground, a corner stays in view for a
median of 51 frames and moves about 190 px.

## 3. Results

### 3.1 UZH-FPV

`eval_uzhfpv.sh all` (runs of 2026-12-03): each sequence from 1.2 s after its first image to the end of the
recording, one profile, a causal estimator on tracks prepared causally, no loop closure. Translation error in %,
rotation error in deg/m, means over the sub-trajectories of 40 to 120 m.

| sequence | samples | translation | rotation | ATE se3 |
|---|---|---|---|---|
| outdoor_forward_1 | 4252 | 0.442 % | 0.0117 deg/m | 0.233 m |
| outdoor_forward_3 | 9959 | 0.365 % | 0.0068 deg/m | 0.317 m |
| outdoor_forward_5 | 1458 | 0.504 % | 0.0138 deg/m | 0.167 m |
| outdoor_45_1 | 1644 | 0.769 % | 0.0226 deg/m | 0.232 m |
| indoor_forward_3 | 5199 | 0.322 % | 0.0145 deg/m | 0.264 m |
| indoor_forward_5 | 404 | 0.747 % | 0.0195 deg/m | 0.119 m |
| indoor_forward_6 | 3000 | 0.755 % | 0.0205 deg/m | 0.435 m |
| indoor_forward_7 | 6786 | 0.581 % | 0.0259 deg/m | 0.331 m |
| indoor_forward_9 | 2251 | 0.398 % | 0.0149 deg/m | 0.140 m |
| indoor_forward_10 | 2507 | 0.589 % | 0.0108 deg/m | 0.236 m |
| indoor_45_2 | 4554 | 0.312 % | 0.0107 deg/m | 0.180 m |
| indoor_45_4 | 3578 | 0.442 % | 0.0159 deg/m | 0.148 m |
| indoor_45_9 | 1631 | 0.514 % | 0.0258 deg/m | 0.180 m |
| indoor_45_12 | 2472 | 0.444 % | 0.0191 deg/m | 0.141 m |
| indoor_45_13 | 3322 | 0.285 % | 0.0158 deg/m | 0.139 m |
| indoor_45_14 | 3739 | 0.353 % | 0.0183 deg/m | 0.187 m |
| outdoor, the four | 17313 | 0.434 % | 0.0101 deg/m | |
| indoor forward rig, the six | 20147 | 0.524 % | 0.0189 deg/m | |
| indoor 45 degree rig, the six | 19296 | 0.373 % | 0.0164 deg/m | |
| indoor, the twelve | 39443 | 0.450 % | 0.0177 deg/m | |
| **all sixteen** | 56756 | **0.445 %** | **0.0154 deg/m** | |

- `CAUSAL=0` (runs of 2026-12-02; the stereo calibration, the masks, the first and the last frame from the whole
  recording): 0.448 % / 0.0154 deg/m over 56560 samples; outdoor 0.425 % / 0.0101, indoor 0.458 % / 0.0177. A clean
  clone gave every tracks file, mask and trajectory of these runs again byte for byte.
- **Against the leader board** (2026-12-01; its figures are over its own six sequences): first 0.375 % /
  0.017 deg/m, second 0.457 % / 0.018 deg/m, third 0.628 % / 0.019 deg/m. Ours is between the first and the second
  in translation and below every entry in rotation; outdoors alone it is close to the first (0.434 % here; 0.420 %
  is the mean of that entry's two outdoor sequences).
- **What the comparison is worth.** The sequences are other flights of the same drone in the same places, not the
  board's. No sequence was held out: the outdoor settings were chosen on outdoor_forward_1, the last two on four
  indoor 45 degree sequences with their ground truth in hand, and all sixteen were then run. The board's entries
  were tuned without their test ground truth. The fair number is the one the board would compute
  ([uzhfpv.md](uzhfpv.md), section 5, has the tables entry by entry).
- **The board's six sequences** (outdoor_forward_9, _10, indoor_forward_11, _12, indoor_45_3, _16) run to the end
  with the same profile (1249 to 2870 poses in the default runs of 2026-12-03). They have no public ground truth,
  so there is no figure, and the board asks that estimates of them are not published, so the trajectories are not
  in this folder.

### 3.2 FGI Masala flights

`eval_masala.sh` (runs of 2026-12-03, tag `rN` then): each recording from its first ground-truth pose to its end,
the settings of its `flight.env` (`CAL=r0r1 NA=0.1 NG=0.1`, the whole image). Position error after a rigid
alignment, without a scale correction, which is the paper's measure; the Sim3 columns are the same with the scale
fitted. A scale above 1: the estimate is short.

| recording | height, speed | poses | path | ATE se3 | ATE Sim3 | Sim3 scale | paper, VINS-Fusion |
|---|---|---|---|---|---|---|---|
| masala_40_4 | 40 m, 4 m/s | 3478 | 716 m | 0.917 m | 0.900 m | 1.004 | 4.64 m |
| masala_60_4 | 60 m, 4 m/s | 4996 | 972 m | 0.967 m | 0.962 m | 1.002 | 2.19 m |
| masala_100_4 | 100 m, 4 m/s | 5026 | 1054 m | 1.704 m | 1.340 m | 0.983 | 9.54 m |

Of the paper's three figures only the 2.19 m was read in its text; the other two come from a machine-read copy of
its table. The settings were chosen on these three recordings with their ground truth in hand (the noise factor on
the 60 m one, at three values).

**The settings tried** (ATE se3 in m; in brackets ATE Sim3 where it tells more):

| setting, as arguments of `run.sh` | 40 m | 60 m | 100 m | |
|---|---|---|---|---|
| `NA=1 NG=1 CAL=r0t0r1t1`: the file's noise, the calibration states of `run.sh` | 0.988 | 1.425 | 2.069 | the baseline drifts by centimetres |
| `NA=1 NG=1`: the file's noise, positions fixed | 0.738 | 0.962 | 1.629 | the lowest at 40 m; on the 60 m flight the body attitude is 4.3 degrees wrong (below) |
| `CAL=r1`: the sensor's noise, only the second camera's rotation a state | 0.864 | 0.954 | 1.886 | |
| none: **the settings of `flight.env`** | 0.917 | 0.967 | 1.704 | the states are physical |
| `LIFT=2 LROW=1 FEJ=0 RELIN=2`: lifted points | 0.768 (0.729) | 0.798 (0.791) | 2.172 (0.869) | the shape is better on all three, the scale at 100 m is a steady 3 % long; twice the time |
| `NR=15`: 15 frames kept raw before a point is linearised | | 1.061 (0.852) | 2.259 (1.234) | the same 3 % at 100 m without lifting |
| `CAL=r1 CALROTRW=0 NA=4 NG=1 W1=0.3`: the noise measured in flight, no rotation walk, the second camera's rows at weight 0.3 | 1.434 (0.564) | 1.574 (0.711) | 0.969 (0.761) | the best shape, the scale 2 to 3 % long at 40 and 60 m |
| `CALSET=<another flight's rotations> CALROT=0.001 CALROTRW=0`: the stereo rotations pinned | | 1.296 (the 100 m flight's), 1.668 (the 40 m flight's) | 1.280 (the 60 m flight's) | |
| `ONECAM=1 PHCAMS=1 PHSTEREO=0 PHXFOLLOW=0 CAL=x NA=0.1 NG=0.1`: one camera | | 3.037 (2.306) | | with lifted points 3.136 (3.075) |

What they showed:

- **The rotation against the bias.** In steady flight the accelerometer reads gravity, and a tilt of the body
  attitude, a horizontal accelerometer bias of g times that tilt, and an opposite tilt of the camera-to-IMU
  rotation leave both the images and the accelerometer as they were. Looking straight down at far ground in a
  gentle flight nothing separates them. With the file's noise and that rotation a state, the 60 m flight ends with
  the rotation 62 to 80 mrad off, a bias of 0.61 to 0.76 m/s2 and a body attitude 65 to 78 mrad from the inertial
  unit's own (`unit_attitude.csv`), and a good ATE all the same. With the sensor's noise the rotation stays at 4 to
  6 mrad, about the same on the three recordings, the bias near or below 0.1 m/s2 once the start has settled, and
  the attitude agrees with the unit's.
- **The scale through a flight** (estimated against true distance per 30 s). With the file's noise it falls
  through every flight, by 2 % at 40 m, 5 % at 60 m and 8 % at 100 m. With the sensor's noise it stays within 1 %
  in cruise at 40 and 60 m. At 100 m it does not: 1.066 at the start, 1.007 to 1.024 in cruise.
- **The 100 m flight's scale is the stereo vergence.** At 97 m, 1 % of scale is 0.03 mrad of vergence (0.013 px),
  and the vergence state is 0.10 to 0.14 mrad off. The error is not made in the climb: the scale is already 3 %
  long at 15 to 20 m, right after the acceleration from hover to 3 m/s, where the accelerometer under vibration
  has 0.04 to 0.09 m/s2/sqrt(Hz) at low frequency (4 to 10 times the file's value, while `flight.env` assumes a
  tenth of it) and the filter believes the speed to 0.1 to 0.5 %. The climb carries that scale up unchanged and
  the vergence state follows it: with the default walk of a rotation state it has a memory of about 4 s. With the
  rotations pinned to the 60 m flight's the scale is within 1 to 2 % all flight and the ATE 1.28 m. The rig is the
  same to 0.04 mrad between the 60 m and the 100 m flight and 0.17 mrad different on the 40 m flight, so a
  calibration from another flight is no cure in general.
- **Without effect at 100 m:** local gravity (9.819), a ten times faster or ten times slower walk of the vergence,
  more keyframes (`NKF=4`), more retained coupling (`LAT=60`), the 60 m flight's rotations as the start with
  0.2 mrad priors; a start in cruise leaves the scale 13 % short. At 0.03 times the file's noise the IMU steers the
  scale within a minute, and the scale then swings between +0.5 % and +14 % (ATE 8.7 m).
- **Lifted points** are kept for a later check and are not in `flight.env`: they make the trajectory's shape
  better where triangulation is poor (at 0.3 px a stereo pair gives the depth to 13, 19 and 32 % at 40, 60 and
  100 m), and they do not stop the rotation running away with the file's noise.

The figures of the scale through a flight, of the body tilt and of the vergence were computed with analysis
scripts that are now in [drone_analysis/](drone_analysis/README.md) (`scale_t.py`, `flight_tilt.py`, `verg.py`,
`climb.py` and others), with the analyses themselves in [drone_analysis.md](drone_analysis.md), section 5. What
this folder gives again is the runs behind them: the trajectories, the scores, the state logs (`STATELOG`) and
the `VERGCOV` lines.

### 3.3 TUM-VI and LaMAria

- **TUM-VI room1**, full length: the same tracks file and the same trajectory byte for byte with the changed
  tracker and estimator (ATE 0.030 m).
- **The regression suite** (`regress.sh quick`, built without the VRS library): the stored references exactly on
  everything this machine runs in double precision (the self-tests, `default_room1`, five simulations), and the
  unit tests pass. Its two single-precision simulations (`sim1_f32`, `simlift1_f32`) differ from their references
  here and print the same line with the binary of n.1: the difference is the machine's.
- **LaMAria** was not run: there is no recording and no VRS library on this machine, and the suite skips those
  runs. The two tests of a predicted pixel against the mask in the GPU front end (`core/src/photo/fe_gpu.rs`) were
  written and never compiled.

### 3.4 On baseline n.5

The same additions on the code of baseline n.5, runs of 2026-12-17 against the stored runs of
2026-12-03:

- **19 recordings, the same to the last digit:** the three flights and the sixteen UZH-FPV sequences give every
  pose and every score of sections 3.1 and 3.2 again; only the column of the time per frame differs.
- The tracker's sources did not change from n.1 to n.5; made again from the images with that build, the tracks of
  outdoor_forward_5 (with its live masks) and of masala_40_4 are the same bytes.
- The regression suite without the VRS library: 15 items pass, the same two single-precision simulations fail.
- `BAWZ` reaches the new `srif bridge` through the shared prediction, and no new path that makes or predicts a
  point goes around `PHMASK` on the CPU.
- **The new rules do not carry over as they are.** The accelerometer-bias jump rule with the Aria profile's
  threshold (`srif bajump`, `BAJUMP=0.12`), applied to the 19 stored trajectories, raises an alarm on 16 of these
  healthy runs. The tracking-lost rule counts points nearer than 100 m, so it is likely unsuited to the 100 m
  flight (not run). The backward smoother was not tried on these data; its output would not be causal.

### 3.5 On the code as it is in this folder

The additions on the code of today. Runs of 2026-12-24, on another machine (16 threads, another CPU) than the runs above:

- **19 recordings, the same to the last printed digit:** the sixteen UZH-FPV sequences give every line of the table
  of section 3.1 again, pooled 0.445 % / 0.0154 deg/m (outdoor 0.434 % / 0.0101, indoor 0.450 % / 0.0177), and the
  three flights 0.917, 0.967 and 1.704 m. The UZH-FPV sequences were taken as converted before (the data set's
  server did not answer that day), the flights likewise; the tracks and the masks were made again.
- **The other data sets see nothing of it:** TUM-VI room1 gives the same tracks file and the same trajectory byte
  for byte as without them, and a 600-frame cut of a LaMAria recording with the Aria profile the same
  trajectory, observation log and smoother records.
- `regress.sh quick` without a LaMAria R_01_easy recording and without a GPU: 14 items pass, in double and in
  single precision. Three fail as they do without the additions: two unit-test items need data files that are not in
  the repository, and `default_room1` has the positions of its reference and one log line more.
- **The viewer** (`viz/README.md`) shows these runs: `run.sh <tag> <seq> VIZ=1`, then `view.sh <tag> <seq>`. The
  images are found through `cam<k>/data.csv` (the flights' are named by a counter, UZH-FPV's by the camera's own
  clock), and a ground truth with a position for every few images is taken as one without holes.
- **Not covered:** the vehicle masks (`PHMASK`) are honoured where the photometric front end makes or predicts a
  point; the points of the SIFT tracker inside the filter (`LIVESIFT`) and of the place rigs (`PLACE`), both newer
  than this work and off on these data sets, were not looked at.

## 4. Getting the results again

Build (a Rust toolchain; no GPU, no VRS library):

    git clone <url> srif
    TARGET=vrs srif/build.sh build --release -p srif -p srif-track -p srif-eval

**UZH-FPV** (`curl`, `unzip`, `awk`; 11.9 GB of archives, 11.6 GB converted; two hours for the sixteen on the
4-core machine, two sequences at a time):

    srif/eval_uzhfpv.sh all                    # the sixteen: the table of section 3.1, last line 0.445 % / 0.0154 deg/m
    srif/eval_uzhfpv.sh all CAUSAL=0           # the preparation from the whole recording: 0.448 % / 0.0154 deg/m
    srif/eval_uzhfpv.sh test                   # the leader board's six: <out>/<seq>_rel.lb.txt, not scored
    srif/tools/uzhfpv_pool.sh rel outdoor      # the pooled figure of a set of the existing runs (indoor, all)

Step by step and with other settings: [uzhfpv_changes.md](uzhfpv_changes.md), section 4.

**FGI Masala** (`python3`, standard library only). The files are taken by hand from the data set's page
(https://doi.org/10.23729/f4c5d2d0-eddb-40a1-89ce-601c252dab35, tab "Data") into `<data>/masala/dl/`: for each
recording `bag files/<rec>.bag` (2.3 to 3.2 GB) and `ground truth/<rec>.txt`, and once `sensor parameters/imu.yaml`,
`left_camera.yaml`, `right_camera.yaml`. On 2026-12-03 a script fetched them, one link request per file; since
then the service asks the browser to solve a challenge for each download, and no script here does that.

    srif/eval_masala.sh                        # 40_4 60_4 100_4: convert, tracks, run; the table of section 3.2

or step by step

    srif/get_masala.sh 60_4                    # convert to <data>/flight/masala_60_4 (TD=18.3, the offset measured on it)
    srif/tracks.sh masala_60_4                 # <work>/tracks/flight/masala_60_4_st.txt
    srif/run.sh rel masala_60_4 OBSLOG=/dev/null          # <out>/masala_60_4_rel.{txt,log,sum}
    python3 -I srif/tools/flight_td.py <work>/tracks/flight/masala_60_4_st.txt <data>/flight/masala_60_4/mav0/imu0/data.csv
                                               # the time offset left in the converted data (60_4: 0.7 ms by the
                                               # sharper of its two estimates)

- The three recordings are converted with the offsets measured on them (17.9, 18.3, 18.2 ms); any other gets the
  converter's 18.1. A recording's `flight.env` is written when missing and holds its settings (`T0`, `MAXR=420`,
  `CAL=r0r1`, `NA=0.1`, `NG=0.1`); arguments of `run.sh` come after it.
- A row of the table of settings: `srif/run.sh <tag> masala_<rec> OBSLOG=/dev/null <the row's arguments>`.
- The pinned runs: `STATELOG=<file>` on the run of the flight that gives the rotations; one line
  `0 a b c 0 0 0 d e f 0 0 0` with the medians of its columns 2 to 4 (a b c, the first camera's rotation) and 8 to
  10 (d e f, the second's) over the middle half of the run is the `CALSET` file. `STATELOG` and `CALSET` need
  absolute paths.
- `VERGCOV=1` prints, each time the sigmas are computed, what the window knows of the vergence and of the speed
  along the velocity, and how the two are tied; `W1=<factor>` is the weight of the second camera's observations.
- The conversion of a recording takes 5 minutes, its tracks 3, a run of the estimator 5 minutes for the 40 m
  flight alone on the machine (88 ms a frame with two threads) and 9 to 13 minutes with a second run beside it;
  twice that with lifted points.

**The suite:** `regress.sh quick`, with `--features vrs` taken out of its build lines
where the VRS library is missing.

The runs are deterministic and do not depend on the number of threads: the same machine and toolchain give these
numbers to the last digit; another CPU or compiler changes the rounding, and the numbers move a little.

**Checked** (2026-12-24, with the code as it is here):

- masala_40_4 from its bag, in an empty data root and an empty work directory (`eval_masala.sh 40_4`): the
  converted files, all 7734 images, the tracks file and every pose are those of the runs of 2026-12-03, and the
  line reads 0.917 m. The other two recordings were not converted again;
- outdoor_forward_5 run again with this estimator: every pose and the trajectory in the leader board's format are
  the same as on 2026-12-03;
- the unit tests pass (the estimator's 47 in double and 43 in single precision, models 16, evaluation 11, tracker
  11), and `regress.sh quick` without the VRS library gives the stored references on everything this machine runs
  in double precision (15 items pass); its two single-precision simulations fail with the output they had before
  `VERGCOV` and `W1` were in.

## 5. What was left out, and why

| data set or recording | why |
|---|---|
| UZH-FPV, the leader board's six sequences | no public ground truth: run, not scored. The board asks that estimates of them are not published |
| UZH-FPV, any other sequence without public ground truth | not run: there is nothing to score it against (`get_uzhfpv.sh` takes any sequence name) |
| UZH-FPV, the event camera's recordings | the estimator takes the frames of a stereo pair: the Snapdragon recording of each sequence was used |
| FGI Masala, the nine other recordings (40, 60 and 100 m at 2 and 3 m/s; 80 m at 2, 3 and 4 m/s) | three were taken to cover the heights at the highest speed. The others were not downloaded (2 to 3 GB each); `get_masala.sh` takes them |
| FGI Masala, the orientation of the ground truth | its convention is unclear: positions only are scored. The inertial unit's own attitude is the reference for the body tilt |
| CMU ALTO (https://metaslam.github.io/datasets/alto/) | the public parts are the subsets of a competition (`round2.zip`, 16.6 GB, was looked at): 500 x 500 images and poses, no raw inertial samples and no intrinsics. A visual-inertial estimator cannot be run on them; the full data set was announced and not out on 2026-12-03 |
| NASA AIRVUE (https://techport.nasa.gov/projects/147022), the drone part | the camera is on a gimbal and the video is synchronised by a phone's clock: no rigid camera-to-IMU geometry and no usable timing |
| NASA AIRVUE, the helicopter bags | not seen. The file service allows little per day (on 2026-12-03 it refused, HTTP 429, after the 120 MB calibration archive and a few link requests); nothing is concluded about them |
| LaMAria | no recording and no VRS library on this machine: not run again there (section 3.3; a cut of a recording on the code of today: section 3.5) |
| the GPU paths | no CUDA on this machine: not compiled |

## 6. Open

- The indoor forward rig: its rotation error is the largest of the three groups and it is yaw; the gyroscope's rate
  about the vertical is 0.24 to 0.47 % high against the ground truth ([uzhfpv.md](uzhfpv.md), section 4).
- The scale of the 100 m flight. What the code lacks is a prior on the rotation of one camera against the other
  (priors are per camera), which would hold a ground calibration of the vergence while the camera-to-IMU rotation
  stays free. `CAL=x` with `CALSET` appeared not to apply the file's rotations (the scale came out as with the
  factory ones); this was inferred from the scale and not traced in the code.
- Lifted points in the far field: better shape on all three flights; not usable with camera positions, intrinsics
  or time offsets as states, so not with the UZH-FPV or Aria profiles.
- The start in the air takes about a minute to shed its tilt error.
- The NASA helicopter bags, on a day with allowance; the nine other Masala recordings.
- The backward smoother on these recordings.

Data: UZH-FPV, CC BY-NC-SA 3.0 (UZH Robotics and Perception Group); FGI Masala Stereo-Visual-Inertial Dataset 2021,
CC BY 4.0 (George et al., Drones 2023, 7, 36).
