# The analyses behind the drone settings, and what a tool would need to repeat them

2026-12-24.

[uzhfpv_flight_summary.md](uzhfpv_flight_summary.md) says what was changed for drone recordings and what it
gave; [uzhfpv.md](uzhfpv.md) and [uzhfpv_changes.md](uzhfpv_changes.md) are the report of UZH-FPV and the list of
its changes. This page is the other half: for every change, the measurement that led to it. What was looked at,
how it was computed, what it showed, what it ruled out, which run decided, and what a program would need to reach
the same verdict on another data set.

It was written after the work, from its commands, their outputs and the stored runs. The scripts are in
[drone_analysis/](drone_analysis/README.md); section 9 says which of them were run again for this page.

## 1. How to read this page

Analyses are numbered, U1 to U46 for UZH-FPV (section 4) and F1 to F28 for the flight recordings (section 5), in
the order in which they were made. Each has the same parts where they apply:

- **Why**: the symptom or the question.
- **Reads / computes**: the inputs and the calculation, with the script.
- **Showed**: the numbers.
- **Read as / Decision / Check**: the conclusion, the setting, and the run that confirmed it.
- **Limits**: what the conclusion rests on, and what is particular to the data set.
- **For a tool**: what carries over, and whether it needs a ground truth.

The decisions, with the analyses behind each:

| decision | data set | pointed to by | decided by | found without ground truth? |
|---|---|---|---|---|
| inertial noise far below the calibration file's: `NA=0.03 NG=0.004` | UZH-FPV | camera rotation states 28 mrad off together, tilt 2 degrees, accelerometer bias wandering (U5 to U8) | a grid of the two factors on one sequence (U9) | the symptom yes (states of the first run); the values within a factor of two, from the scatter at rest (4.2, computed afterwards) |
| stereo rotation refitted from the images (`--xcal`, then live) | UZH-FPV forward rig | 2 to 8 stereo matches per frame; matches 2 px to one side of their epipolar lines (U10 to U12) | matches per frame, then the score (U13) | yes |
| drone's own frame masked | UZH-FPV | the images (U20) | a small gain; kept | yes |
| stiffer bias walks: `BAW=2e-4 BGW=1e-5` (the file: 2e-3, 4e-5) | UZH-FPV | bias states following the manoeuvres (U8, U17); an analysis that pointed the other way (U18) | a sweep both ways (U19) | no: the walk that matches the sensor's change between rests is the worst of the sweep (4.5) |
| first bias prior `BA0=0.03`; run from the start of the recording | UZH-FPV | scale 2 to 3 % off in the 9 s after the take-off (U21) | runs on three sequences (U23) | partly |
| estimate scored on the camera's clock | UZH-FPV | ground truth's rotation rate 16 ms behind the gyroscope (U24, U25) | `gt_clock.py` on every sequence | needs the ground truth by nature |
| principal points as states: `CAL=r0t0r1t1i0i1 CALINT=2,3` | UZH-FPV, found on the indoor 45 degree rig | yaw error growing with length; every inertial cause excluded one by one (U26 to U30) | all intrinsics as states, then subsets on every rig (U31 to U35) | the diagnosis partly (states that repeat between flights); the choice of subset no |
| a walk of its own for the vertical accelerometer bias: `BAWZ=1e-2` | UZH-FPV | accelerometer norm at rest 9.74 to 10.20 m/s2 and lower after the flight; bias falling 0.3 m/s2 after the take-off (U36 to U38) | runs (U39) | the symptom yes; the value no |
| preparation without looking ahead: `T0=1.2`, `END=all`, live masks, live stereo fit | UZH-FPV | four separate analyses (U41 to U45) | all sixteen against the whole-recording form | mostly |
| images paired by sequence number; a time offset per recording (`TD`) | Masala | 312 of 5180 pairs lost; stamps that are times of arrival (F2, F3) | `flight_td.py`, two estimates (F4) | yes |
| fisheye model refitted to the pinhole calibration | Masala | the tracker has one model (F5) | fit residual 0.10 and 0.04 px | yes |
| rotations only as calibration states: `CAL=r0r1` | Masala | baseline vector drifting 37 mm; `th0` at 62 to 80 mrad (F8 to F11) | runs with each subset | the symptom yes |
| inertial noise a tenth of the file's: `NA=0.1 NG=0.1` | Masala | tilt 65 to 78 mrad off against the unit's own attitude, with a bias of g times it (F12 to F15) | three values on one flight; the setting with which the states are physical (F16) | the symptom yes (`flight_tilt.py` or the state log); the value no |
| lifted points left off, kept for a later check | Masala | parallax of the tracks (190 px in the median) against a stereo disparity of 1 to 3 px (F17) | runs (F18): a better shape, the scale error stays | the measurement yes |
| scale 2 to 7 % long, wandering: not resolved | Masala | scale by time and height (F19 to F21); the stereo vergence 0.5 to 0.75 mrad off with a believed sigma of 0.01 to 0.09 (F22 to F27) | short runs (F28): nothing adopted | no |

Two things stand out when the table is read down its last column.

- **What a tool can find on its own is the fault, more than the setting.** A wrong noise file, a rig that has
  moved since its calibration, a bias that moves, a calibration state that absorbs something: each has a
  signature in the samples, in the tracker's log or in the states of a first run. The value that was then set
  came nearly every time from runs scored against a ground truth; the inertial noise of UZH-FPV is the one case
  where the samples at rest give it too.
- **One analysis pointed the wrong way** (U18: the gyroscope bias that the ground truth implies) and only the
  sweep after it showed that. A tool has to print what a measurement cannot tell apart, next to the measurement.

## 2. The order of work on a new data set

The order in which the questions were settled, with hindsight: each stage removes causes that would otherwise be
mistaken for the next one's. The stages A to C need no ground truth.

**A. The recording, before anything runs.**

| question | how | verdict that mattered here |
|---|---|---|
| are the streams whole, and what are their stamps | rates, gaps, steps of the stamps of each stream (U2); for a ROS bag `stamps.py`, `stamps2.py` (F2, F3) | UZH-FPV: clean. Masala: the stamps are times of arrival (inertial samples 17 ms late in the median and up to 40 ms, the two images of a pair up to 12 ms apart); a pairing by stamp loses 312 of 5180 pairs |
| the phases: rest, carried, flight, landing, shocks | sd of the accelerometer in bins (U3), `tools/uzhfpv_takeoff.awk` (U4), `quiet.py` (U41), the first sample above 100 m/s2 (U40) | where a run can start and must end |
| is the calibration file's inertial noise the sensor's | the density at rest and in flight from the samples (`imu_psd.py`, F26), against the file | UZH-FPV: the file 37 to 450 times the scatter at rest (found from the runs, U9; the scatter at rest was computed afterwards, 4.2). Masala: the file 16 times the data sheet, and the accelerometer in flight 3 to 11 times the file below 2 Hz |
| does the accelerometer bias move | its norm at rest before and after the flight, against g (`restnorm.awk`, `restbias.awk`, U37) | UZH-FPV: 9.74 to 10.20 m/s2, and up to 0.38 lower after a flight |
| the ground truth: its clock, its frame, where it starts and ends | `gt_clock.py` (U25), `gt_td.py` (U6), the time axis of U42 | UZH-FPV: on the camera's clock indoors, mixed outdoors; it ends before the landing or seconds after it |
| the camera model | fit of the estimator's model to the given one (F5) | residual in px |

**B. The tracks, before the estimator.**

| question | how | verdict that mattered here |
|---|---|---|
| does the stereo calibration hold | the tracker's line `cross-camera matching:` (U11, F8); the fit by parts of the recording (`xcal.py`, U12) | forward rig: quartiles off centre by 2 px, 11 % within the gate; the same 6 mrad on every recording of the rig |
| is the drone in its own images | `srif-track mask` and its share of the image (U20) | 9.6 % of the left image |
| the camera-to-IMU time offset | `tools/flight_td.py` on the tracks (F4) | Masala: 18 ms, from the images' rotation against the gyroscope |
| how the scene constrains depth | `parallax.py` (F17): life and displacement of the tracks, displacement across the cameras | Masala: 190 px along a track, 3 px across the pair |
| can a live fit be trusted before the flight | the trace of the live stereo fit (U45) | not while the drone is carried: only the share within the gate tells |

**C. A first run, read without ground truth.**

| question | how | verdict that mattered here |
|---|---|---|
| are the calibration states where they can be | end of the log: `camera rotations (mrad)`, `camera positions (mm)`, `camera k intrinsics ... | largest |value| / prior sigma`; over time: `STATELOG` | 28 mrad on both cameras together (U5); a baseline vector that moves by 37 mm during a flight and comes back (F10); a principal point that repeats between flights (U34) |
| are the biases where they can be | the bias columns of the trajectory (U8, U36), against the rest values of stage A | a horizontal bias of 0.3 to 0.7 m/s2 = g times the tilt (U8, F13) |
| is the attitude right | where the inertial unit gives its own attitude, `flight_tilt.py` (F13) | 65 to 78 mrad |
| what the estimator believes | `VERGCOV=1` (F27), the formal sigmas of the log | a believed sigma a tenth of the error |

**D. The same run against the ground truth.**

| question | how |
|---|---|
| the score, by length, split into yaw and tilt | `srif-eval fpv --detail` (U1, U26); `analyse.py` for positions only (F7) |
| a time shift, a scale, an error along the track | `poserr.py` (U14) |
| the scale through the flight | `scalet.py` (U16), `scale_t.py` with height and speed (F19), `scale_dir.py` (F20) |
| a rate error of the heading | `posyaw.py`, `poslag.py`, `rotdrift.py` (U27); one line per run with `cmp.sh` |
| the gyroscope alone | `gyroyaw.py` (U30), `gscale.py` (U22) |
| the accelerometer alone | `accscale.py` (U15), `accbias_t.py` (U38), `imu_dv.py` (F26) |
| where on the flight | `srif-eval fpv --dump` in bins of the start time (U17); `climb.py`, `start_v.py` for the climb (F24, F25) |

**E. Deciding.**

- One change at a time on one sequence, then on every sequence, pooled (`tools/uzhfpv_pool.sh`, `tables.sh`). A
  candidate was called good from five results once, and the long flights of another rig then showed its cost
  (U32).
- When two changes go in together, each alone on the sequences that got worse (U35).
- The states at the end of a run of the candidate, next to the score. On the flights the lowest error came with
  states that cannot be true, and the setting was not kept (5.8, 5.9).
- The checks of section 6.

## 3. What the analyses read

| file | made by | content |
|---|---|---|
| `<seq>/mav0/imu0/data.csv` | the converters (`get_uzhfpv.sh`, `tools/masala_convert.py`) | `t[ns], gyroscope (3, rad/s), accelerometer (3, m/s2)` |
| `<seq>/mav0/cam0/data.csv`, `times.txt` | the converters | frame times on the IMU's clock; UZH-FPV's `times.txt` has the camera's stamp too |
| `<seq>/groundtruth.txt` (UZH-FPV) | the data set | `t p(3) q(x y z w)`, 500 Hz, on the data set's clock (U25) |
| `<seq>/mav0/mocap0/data.csv` | the converters | `t[ns], p(3), q(w x y z)`; UZH-FPV on the IMU's clock, Masala at the image times |
| `<seq>/timeshift.txt`, `kb.txt` | the converters | Kalibr's camera-to-IMU shift; the fisheye model |
| `<seq>/unit_attitude.csv` (Masala) | `tools/masala_convert.py` | the inertial unit's own attitude per sample |
| `<seq>/flight.env` | `get_masala.sh` | `T0`, `MAXR`, `CAL`, `NA`, `NG` of a flight recording |
| tracks file `work/tracks/<set>/<seq>_st.txt` | `tracks.sh` | header lines `S E I N [E1 C]` (among them `E` and `E1`, the two cameras against the IMU, and `N`, the two noise densities), then per frame `F t n_imu n_obs`, the inertial samples, and `id [cam] x y` per observation, in normalised coordinates |
| tracker log `..._st.klt.log` | `srif-track` | `cross-camera matching: ... quartiles ... within 1.5 px`, `cross-camera calibration: ... rotated by ... mrad`, `cross-camera calibration, live: ...`, `masks of camera 0: ...`, `mask: N tracks ended on the vehicle`, `stereo: N right-camera matches per frame`, track lengths and causes of loss |
| trajectory `work/out/<seq>_<tag>.txt` | `run.sh` | per frame `t p(3) q(w x y z) v(3) ba(3) bg(3) observations points gated ms`: 21 columns, the last one the run time. The time has 12 digits: at times of 1.5e9 s that is 10 ms (U24, F7) |
| `work/out/<seq>_<tag>.lb.txt` (UZH-FPV) | `run.sh` with `tools/uzhfpv_submit.awk` | the trajectory in the board's format on the camera's stamps |
| `.fpv`, `.sum` | `run.sh` | the board's measure; ATE and the scale of a similarity fit |
| estimator log `work/out/<seq>_<tag>.log` | `run.sh` | at the end: `camera k intrinsics, estimate - factory (sigma)`, `camera rotations (mrad)`, `camera positions (mm)`, `gyroscope matrix Dg`, `time offset td`; with `VERGCOV=1` the believed sigma of the stereo rotation |
| state log (`STATELOG=<absolute path>`) | `srif` | per frame `t th0(3) ta0(3) th1(3) ta1(3) ba(3) bg(3)`: the rotation and position states of both cameras (rad, m) and the biases |

Two conventions cost time and are worth a line in any tool: quaternions are `w x y z` in the estimator's files and
`x y z w` in the data set's and the board's; and `STATELOG` and `CALSET` want absolute paths.

## 4. UZH-FPV (a racing quadrotor)

Sixteen sequences with public ground truth on four rigs (outdoor and indoor, forward and 45 degrees down), a
stereo pair of fisheye cameras at 30 Hz and an IMU at 500 Hz. Sections 4.1 to 4.6 are the outdoor work, nearly
all of it on one sequence, outdoor_forward_1; 4.7 and 4.8 came between the two; 4.9 to 4.11 are the indoor work;
4.12 is the causal preparation. Scores are
the leader board's relative error, translation in % and rotation in deg/m, as `srif-eval fpv` computes it.

### 4.1 The measure, and what a recording holds (U1 to U4)

- **U1, the measure against its reference (`rpg_check.py <ground truth> <trajectory>`).** The script calls the
  functions of `rpg_trajectory_evaluation` itself (association within 20 ms, path length along the matched
  ground truth, pairs of 40 to 120 m, the error of the relative pose) on the two files that `srif-eval fpv` reads.
  - Showed: the same sample counts and the same numbers at every length. From then on `.fpv` is the score of
    every decision, `--detail` splits it by length and into yaw and tilt, `--dump` writes one line per
    sub-trajectory.
  - Worth knowing of this measure: an error of constant size weighs most at 40 m, and a short flight has few
    samples at the long lengths.
- **U2, inventory.** Spans and steps of the stamps of each stream (the IMU has no gaps; the images drop frames, up
  to 0.1 s), the two image lists compared, the calibration read. The data set's noise file went into the tracks
  file as it was (`N 0.1 0.05`) and its walks into the first profile (`BAW=2e-3 BGW=4e-5`).
- **U3, the phases of a recording.** The six inertial channels in bins of 4 s: means, the sd of one gyroscope and
  one accelerometer axis, the largest norms.
  - Showed: the accelerometer's sd is 0.03 m/s2 at rest, 0.5 to 2.5 while the drone is carried, 4 to 8 in flight
    (the motors), and the landing has spikes of 100 m/s2.
- **U4, take-off and landing from the samples (`tools/uzhfpv_takeoff.awk`).** Windows of 1 s every 0.25 s; sd of
  the accelerometer's norm and the largest sd of a gyroscope axis. The flight begins at the first window above
  2.5 m/s2 that is followed by 16 such windows out of 20; the rest before it is the last window below 0.12 m/s2
  and 0.01 rad/s; the landing likewise from the end.
  - Checked: within 0.5 s of the first ground-truth stamp on the four outdoor sequences, and on the two outdoor
    test sequences at the 372 s and 674 s that the leader board gives as the start of its evaluation.
  - The thresholds are those of motors that shake the IMU by more than 2.5 m/s2 and of a stand on the ground
    before the flight.

### 4.2 The first run, and the inertial noise (U5 to U9)

- **Symptom.** As distributed: 1.370 % / 0.0481 deg/m over the whole recording, 3.391 % over the flight alone.
  The translation error is 0.87 m at every length, and the rotation error is tilt: 3.4 degrees against 0.4 of yaw
  at 40 m (`--detail`).
- **U5, the end of the estimator's log.** `camera rotations (mrad)`: both cameras' rotation states end 28 mrad
  from the calibration, together, 8 sigma of their prior of 3.49 mrad.
- **U6, is the reference at fault (`gt_td.py <sequence>`).** The body rate of the ground truth's attitude (over
  20 ms) against the gyroscope read at t + tau, tau from -150 to +150 ms; once component by component, which
  also needs the two frames to be the same, once with the norms only.
  - Showed: tau within 10 ms of zero on the four sequences, the same frame. The minimum is flat (0.0318 against
    0.0339 rad/s rms): "zero within 10 ms", no more. Section 4.8 looks at this clock again, with a sharper tool.
- **U7, the tilt of the estimate (`tilt.py <ground truth> <trajectory>`).** The direction of gravity in body axes
  from both attitudes; the angle between them; the time shift of least rms; the mean of the difference per
  component, where a constant rotation between the frames shows.
  - Showed: 2.16 degrees in the mean, not a time shift, with a constant 0.031 about one axis: the size of the 28
    mrad of U5.
- **U8, the bias columns of the trajectory** (every 150th line): the accelerometer bias wanders by 0.3 to 1 m/s2;
  0.28 m/s2 in y is g times that same tilt.
- **Read as.** Tilt, accelerometer bias and camera-to-IMU rotation are traded against each other, and only an IMU
  that is believed too little allows it. The file has 0.1 m/s2/sqrt(Hz) and 0.05 rad/s/sqrt(Hz).
- **U9, a grid of the noise factors** on outdoor_forward_1 (flight only):

  | `NG`, `NA` | translation | rotation | ATE |
  |---|---|---|---|
  | 1, 1 | 3.391 % | 0.0400 | 1.249 m |
  | 0.1, 1 | 1.945 % | 0.0328 | 0.703 m |
  | 0.02, 1 | 1.724 % | 0.0236 | 0.703 m |
  | 0.02, 0.3 | 1.515 % | 0.0242 | 0.579 m |
  | 0.1, 0.3 | 2.108 % | 0.0282 | 0.785 m |
  | 0.02, 0.1 | 1.248 % | 0.0162 | 0.529 m |
  | 0.004, 0.1 | 1.002 % | 0.0158 | 0.477 m |
  | 0.004, 0.03 | 0.767 % | 0.0132 | 0.393 m |

  Later, on the tracks of 4.3 and 4.6: `NA=0.01` 0.696 % against 0.624 % at 0.03; `NG=0.002` 0.564 % against
  0.563 % at 0.004. Without calibration states (`CAL=`) at `NG=0.02 NA=0.3`: 5.547 %, a scale 19 % off.

- **Check.** With `NG=0.02 NA=0.1` the mean tilt of U7 is 0.54 degrees instead of 2.16, and the first camera's
  state stays at about 1 mrad. The second camera's stays at (7, 3, -2) mrad in every run of the grid: 4.3.
- **Decision.** `NA=0.03 NG=0.004`, that is 3e-3 m/s2/sqrt(Hz) and 2e-4 rad/s/sqrt(Hz).
- **What it rests on.** The grid, on one sequence, with its ground truth. No density was measured from a
  stretch at rest during the work.
- **Computed for this page.** `quiet.py` prints the scatter of the samples in the second at rest at the start of
  a recording: 0.0018 to 0.0025 rad/s and 0.031 to 0.043 m/s2 per sample at 500 Hz, on one sequence of each
  rig. If that noise is white up to 250 Hz, it is 1.1e-4 to 1.6e-4 rad/s/sqrt(Hz) and 2.0e-3 to 2.7e-3
  m/s2/sqrt(Hz). The values of the grid are 1.1 to 1.8 times that; the file's are 310 to 450 and 37 to 50 times.
  So the samples at rest would have given the setting within a factor of two, without a run.
- **For a tool.** The density at rest from the samples (every recording has seconds at rest), next to the file's:
  a ratio of tens or hundreds is the finding, before any run. Then U5 and U8 on the first run, which need no
  ground truth: a rotation state at several sigma of its prior, the same on both cameras, and a horizontal bias
  of g times that angle.

### 4.3 The stereo rotation of the forward rig (U10 to U13)

- **U10, the tracker's own summary.** Cross-camera matches per frame: 2 to 8 on the forward rig, 66 on the 45
  degree rig, 88 on TUM-VI with the same tracker.
- **U11, the distance of the matches from their epipolar lines.** The tracker was made to log it for every match
  that passed the search forwards and back, before the gate: quartiles of the signed distance, shares within 1.5,
  3 and 6 px (the line `cross-camera matching:` that every stereo run now prints); and to dump the matches
  (`SRIF_TRACK_XDUMP=<file>`, a switch of that day that is not in the code now).
  - Showed: on the forward rig the matches lie 2 px to one side with a narrow spread. A calibration, not a
    matcher: the gate of 1.5 px refuses nine in ten.
- **U12, the rotation that removes it (`xcal.py <sequence>`, on the dump).** With E from the calibrated chain and
  unit rays b0, b1: the residual n . b1 with n the normal of the epipolar plane, linearised in a small rotation of
  the second camera, reweighted least squares (Huber at 1 px). Over all matches and over six parts of the
  recording.
  - Showed: 5.1 to 6.5 mrad about the first axis on the three forward recordings, 4.0 to 6.9 in their parts (one
    part with few matches apart); the 45 degree rig 1 mrad. The rotation about the second axis, the vergence,
    scatters between parts from -0.8 to 13 mrad: the epipolar constraint hardly holds it.
  - The estimator's states had said the same in U9: (7.0, 3.2, -2.3) mrad.
- **U13, the fit inside the tracker (`--xcal <n>`)**, from n images spread over the recording. The first
  acceptance test asked for a larger share within the gate and refused the 45 degree rig's fit (93 % before and
  after, though better centred); it was changed.
- **Check.** 0.767 % to 0.624 %; 37 to 45 matches per frame; the second camera's state ends at 1.0 mrad about the
  first axis instead of 7.0. A faster walk of the rotation states (`CALROTRW=0.05`) on top: no change.
- **Limits.** The formal sigma of the fit (0.02 mrad) is far below the scatter between parts; the scatter is the
  uncertainty. One rotation per recording assumes a rig that does not move during it. The vergence stays with the
  estimator's states.
- **For a tool.** The line `cross-camera matching:` is the detector and needs nothing: quartiles that are not
  centred on zero, or a share within the gate far below 90 %. The fit by parts of the recording is the second
  step: it says whether the offset is the rig's (the same in every part and on every recording of a day).

### 4.4 What is left of the position error (U14 to U17)

- **U14, `poserr.py <ground truth> <trajectory>`.** A scan of the time shift (rigid alignment at each); the scale
  of a similarity fit; the error along the track, with its correlation with speed; the ratio of the estimator's
  speed to the true one.
  - Showed (`NG=0.02 NA=0.1`): no time shift (5 ms), a vertical error of 6 cm, a scale of 0.972 and a speed 2.5 %
    high.
- **U15, is it the accelerometer (`accscale.py <sequence> [g]`).** The specific force that the ground truth
  implies (positions smoothed with a Gaussian of 0.05 to 0.2 s, differentiated twice, plus gravity, in body axes
  through the ground truth's attitude) against the accelerometer smoothed alike: scale and bias per axis, and one
  scale for the three.
  - Showed: one scale of 1 within 0.5 % on the four sequences; biases below 0.1 m/s2 in x and y, 0.04 to 0.19 in
    z. Not the sensor. The scales per axis move with the smoothing width and were not used.
- **U16, the scale over time (`scalet.py <ground truth> <trajectory> [window s]`).** In windows of 4 s the ratio
  of the summed chords (0.5 s) of estimate and ground truth, next to the bias states.
  - Showed: the ratio moves between 0.98 and 1.03 through the flight, and one camera alone does the same. So the
    error is neither a constant nor the stereo pair's.
- **U17, where on the flight (`srif-eval fpv --dump`, in bins of 3 s of the start time).** The rotation error of
  the sub-trajectories is 0.4 to 0.7 degrees for most start times and 1.2 to 1.7 for those that start at the
  take-off and at 21 to 27 s, where the estimator's z gyroscope bias moves by 6 mrad/s. The scale is high in the
  first 8 s (1.05, 1.03).
- **Limits.** U15 differentiates positions twice: it needs a dense and accurate ground truth. A sub-trajectory is
  filed under its start but its error is made anywhere along 5 to 25 s.

### 4.5 The bias walks (U18, U19)

- **U18, the gyroscope bias that the ground truth implies (`gbias.py <sequence> [<trajectory>] [window s]`).** In
  windows of 4 s the constant bias with which the integrated gyroscope gives the ground truth's rotation over the
  window (three Gauss-Newton steps), next to the estimator's bias.
  - Showed: the implied z bias goes from +0.001 to -0.008 rad/s between 16 and 28 s of outdoor_forward_1, and the
    estimator's makes the same step one window later.
  - First read as: the bias jumps and the filter lags it, so the walk should be looser.
- **U19, the walks swept both ways** (outdoor_forward_1, with the stereo refit and the masks):

  | `BAW`, `BGW` | translation | rotation |
  |---|---|---|
  | 2e-3, 4e-5 (the file's) | 0.624 % | 0.0134 |
  | 5e-4, 4e-5 | 0.563 % | 0.0125 |
  | 5e-4, 2e-4 | 0.650 % | 0.0136 |
  | 5e-4, 1e-5 | 0.545 % | 0.0121 |
  | 2e-4, 4e-5 | 0.542 % | 0.0132 |
  | 1e-4, 4e-5 | 0.532 % | 0.0124 |
  | 2e-4, 1e-5 | 0.508 % | 0.0118 |

  (The first row is without the masks, which are worth 0.013 points.) Over the four outdoor sequences:
  `BAW=2e-4 BGW=1e-5` 0.550 %, `BAW=1e-4 BGW=4e-6` 0.545 %, the first with 500 points 0.538 %; the order changes
  from sequence to sequence.
- **Read as.** The sweep refuted the reading of U18: the looser gyroscope walk is the worst row, the stiffer the
  best. What U18 measures is everything that makes gyroscope and reference disagree over 4 s: on other sequences
  its windows show 12 to 21 mrad/s, which no bias does.
- **Decision.** `BAW=2e-4 BGW=1e-5`: stiffer than the file's walks, "which let the biases follow the errors of
  the images".
- **What it rests on.** The sweep, one run per setting, every row of the table on one sequence. Differences of 0.01
  points between rows are not shown to be more than the effect of any change of the tracks.
- **Against the sensor's own drift (arithmetic for this page).** A walk w lets a bias move by w times the root
  of the time, one sigma. In 47 s `BGW=1e-5` allows 0.07 mrad/s, the file's 4e-5 0.3 mrad/s and 2e-4 1.4 mrad/s.
  Between the rest before the take-off and the rest after the landing the gyroscope's reading changes by 1 to 4
  mrad/s (U29; indoor_45_14: -1.1, +1.5, -0.9 mrad/s in 47 s). So the walk that matches the sensor's real change
  is the worst row of the table, and the best row allows less than a tenth of it. The accelerometer likewise:
  2e-4 allows 0.0014 m/s2 in 47 s where the norm at rest changes by 0.03 to 0.15 m/s2 (U37). The stiff walks are
  not a model of the sensor. Why they score better was not established; the working reading is the profile's,
  that a looser bias follows the errors of the images during manoeuvres.
- **For a tool.** No analysis here predicts the value, and the change between rests is not a recipe for it. What
  can be reported without ground truth is how far each bias state moves during manoeuvres (U8), next to the change
  of the sensor between rests (U29, U37): a state that swings more within seconds than the sensor changes in a
  flight is following something else.

### 4.6 The drone in its own images (U20)

- **Why.** The left image of the forward rig shows the drone's own frame, and corners found on it do not move
  with the scene.
- **U20a, a temporal statistic (`tstd.py`, `maskstat.py`).** The sd over time of every pixel, over 150 to 200
  images: where is it small? The top 40 rows are, and so is much of the lower image. Not a detector.
- **U20b, edges that stay in place (`srif-track mask`).** Over 300 images in which the scene has moved: a pixel
  belongs to the vehicle where the gradient of the mean image is strong (above 3 grey levels per px) and at least
  half the mean of the gradients; groups below 30 px dropped, the rest grown by 10 px, and what that cuts off from
  the image centre masked too; a mask above 40 % of the image is refused.
  - The first version took all images and masked 72.5 %: the images at rest, in which every edge stays in place.
  - Showed: 9.2 to 9.8 % of the left image and 0.8 % of the right on the three forward recordings; nothing on the
    45 degree rig's left image. The masks were looked at as pictures.
- **Check.** 0.576 % to 0.563 %, tracker and estimator masked together; the two were not separated.
- **Limits.** A recording with motion; an edge of the scene that is in view all flight long would be masked. On
  the two outdoor test sequences the share is 1.4 % and 0 %, on the same rig: not explained.
- **For a tool.** `srif-track mask` is the tool; its report (share of the image per camera) is the verdict.

### 4.7 The seconds after the take-off (U21 to U23)

- **Symptom.** Over the four outdoor sequences the two short flights are at 0.84 to 0.98 %, the two long ones at
  0.44 to 0.51 %.
- **U21, the scale in windows of 3 s next to the bias states** (`scalet.py` with a window of 3 s, on the short
  flights). In the first 9 s the path is 2 to 3 % long while the accelerometer bias swings by 0.1 to 0.2 m/s2; from
  9 to 12 s on the bias is steady and the ratio is 1.00. A flight with 20 s of ground truth is mostly that.
- **U22, a gyroscope matrix against the ground truth (`gscale.py <sequence>`).** The mean body rate of the ground
  truth over 0.1, 0.2 and 0.5 s against the gyroscope integrated over the same interval; least squares for a
  matrix and a bias.
  - Showed: the diagonal within 1 % of one, with sign and axis changing from sequence to sequence and with the
    interval; the residual hardly falls against a bias alone (0.0054 against 0.0058 rad/s). Nothing to model.
  - The same as states (`CAL=...gm`) confirms it the hard way: 1.471 % against 0.892 %, and the states end 7
    sigma from their prior.
- **U23, runs on three sequences**: the first bias prior `BA0=0.03` (from `run.sh`'s 0.1) a little better on all
  three; `BA0=0.015` better in translation and worse in rotation; a start at the beginning of the recording, so
  that the biases settle while the drone is carried, better on the short flights; a time-offset state and the
  safe-start switch of the calibration states nothing.
- **Decision.** `BA0=0.03`; the run goes from the start of the recording. The four sequences: 0.550 % to 0.524 %.
- **What it rests on.** Three sequences with their ground truth, none held out.
- **For a tool.** U21 without ground truth: the swing of the bias states in the seconds after the take-off, and
  the speed against it. The start of the run is a property of the recording (is there motion before the flight
  during which the biases can settle), which `quiet.py` and the phases of U3 show.

### 4.8 The clock of the ground truth (U24, U25)

- **Symptom.** The first indoor sequence scores 0.636 % / 0.0375 deg/m with 2 degrees of yaw error at 40 m, and
  `gt_td.py` (U6) has its minimum at 16 ms: the size of Kalibr's camera-to-IMU time shift.
- **U24, the score against a shift of the estimate's stamps.** `awk` adds d to the time column and `srif-eval fpv`
  scores, for d from -10 to +30 ms.
  - Found on the way: the estimator writes the time with 12 digits, which at times of 1.5e9 s is a rounding to
    10 ms. `exact_t.awk` puts every pose back on the time of its frame (nearest within 6 ms) before the shift is
    applied. The same trap is in 5.6.
- **U25, the two clocks without the estimator (`gt_clock.py <sequence> ...`).** Position clock: the squared norm
  of the specific force that the positions imply (smoothed, differentiated twice, plus gravity) against the
  squared norm of the accelerometer, correlated over lags of +-50 ms. Orientation clock: the norm of the rotation
  rate from the quaternions against the norm of the gyroscope, the same. Norms need no frame.
  - Showed: indoors the ground truth is on the camera's clock: 9 of 12 sequences within 2 ms of the camera's
    shift, three halfway (-8.3 to -9.1 ms). Outdoors two sequences agree with the shift and two are at zero.
  - The position clock is unusable outdoors and on a slow flight (correlation low, or the peak at the end of the
    scan); the conclusion is from the orientation clock.
- **Decision.** The estimate is scored on the camera's stamps (`tools/uzhfpv_submit.awk`, which is also the
  board's format). Outdoor 0.524 % / 0.0126 to 0.508 % / 0.0107; indoor 0.580 % / 0.0331 to 0.545 % / 0.0242.
- **Limits.** The data set is not on one clock throughout; outdoor_forward_1 scores worse this way (0.470 % to
  0.500 %). Why the sequences differ is not known.
- **For a tool.** `gt_clock.py` belongs before the first score on any data set with a ground truth: 16 ms were a
  quarter of the indoor rotation error.

### 4.9 The indoor 45 degree rig: an estimate that turns too far (U26 to U35)

The longest search of the work. Its order matters more than any one tool: each step removed one explanation.

- **U26, the error by length, split into yaw and tilt (`--detail`, pooled per rig).** On the indoor 45 degree rig
  the rotation error is yaw and grows with the length, 1.1 degrees at 40 m to 3.5 at 120 m (0.03 deg/m at every
  length), while the tilt stays at 0.5. An error per metre that does not fall with the length is a rate, not
  noise. The paths are 0.5 to 2 % long, and the camera rotation states end 7 to 13 mrad from the calibration,
  both cameras together.
- **U27, the yaw rate error, three ways.**
  - `rotdrift.py <sequence> <trajectory>`: in windows of 2 s the rotation of the estimate against the ground
    truth's over the window, as a rate in body axes, next to the mean rate. The estimate turns 2 to 4 mrad/s too
    far about z on flights that turn at 0.54 to 0.63 rad/s: 0.4 to 0.65 % of the rate.
  - `posyaw.py <sequence> <trajectory> [window s]`: in windows of 10 s the rotation that lays the estimated
    positions on the true ones, and the rotation between the two attitudes; the slope of each yaw over the
    flight. The two agree within 0.1 to 0.3 mrad/s: the path turns as the attitude does. So the error is the
    estimate's and not one of the ground truth's attitude.
  - `poslag.py <sequence> <trajectory>`: in windows of 10 s the time lag of least residual, then scale and yaw
    of a similarity fit. No trend of the lag (so no clock running at another rate); the same yaw slope; a scale
    0.7 to 2 % long on this rig and within 0.5 % on the forward rig.
  - The slope of `posyaw.py` became the figure for every later run: `cmp.sh <sequence> <tag> ...` prints one
    line per run with the score, this slope, the mean scale of `poslag.py` and the z accelerometer bias every 6 s.
- **Ruled out, in this order.**

  | suspect | test | result |
  |---|---|---|
  | gyroscope scale | U22 indoors: the z scale of the six flights is 0.9974 to 1.0020 | no |
  | gyroscope bias pulled away | U28 `gbias.py` with windows of 6 s: the estimator's z bias goes -3.2 to -5.3 mrad/s in 36 s where the implied one stays within 0 to -2.8 | it moves, see U29 |
  | the bias itself | U29 `restbias.awk`: the gyroscope's mean in the quietest second before the take-off and after the landing. z changes by -4.0 to +1.3 mrad/s over a flight; on indoor_45_14 by -0.9 where the estimate moves -2.1 | part of the walk is real |
  | the gyroscope at all | U30 `gyroyaw.py`: the gyroscope integrated alone from the ground truth's first attitude, with the bias taken linear between the two rests. After 16 to 32 rad of turning it is within 0.01 to 0.06 rad of the true yaw: -1.2 to +1.7 mrad/s, where the estimator has 0.9 to 4.3 | no: the gyroscope alone is better than the estimate |
  | a stiffer gyroscope bias | `BGW=1e-6`: slope -3.85 against -4.25 mrad/s | no |
  | camera rotation prior, time offset state, accelerometer prior and matrix | `CALROT=15`, `CAL=...td`, `BA0=0.1`, `CAL=...am` | no |
  | the second camera | one camera alone: -3.76 against -4.25 mrad/s | no |
  | the focal lengths | as states with a prior of 1 px and of 4 px: they move 0.4 to 1.3 px, the slope stays | no |

  With the gyroscope cleared by U30, what turns the estimate had to be on the side of the images.
- **U31, all intrinsics as states** (`CAL=r0t0r1t1i0i1`, default priors). indoor_45_14: 0.610 % / 0.0398 to
  0.323 % / 0.0126, slope -4.25 to -1.12 mrad/s.
  - What they found (the log's `camera k intrinsics, estimate - factory (sigma)`): the first camera's principal
    point -2.3 px in x on indoor_45_14 and -2.5 on indoor_45_13, two flights of one day; the second camera's -1.3
    on both. And the first camera's rotation state about its second axis, 6.9 mrad before, ends near zero.
  - Read as: the estimator had been putting the principal point into the camera's rotation, the only place it
    had. On a fisheye the two are not the same, and what was left over turned the estimate.
  - Looser priors (4 px, 5e-3) are no better and let the second camera wander: 7 px of principal point against 20
    mrad of rotation on indoor_45_13. A loose intrinsic and a free rotation are nearly one freedom.
- **U32, the same on every rig.** Better on both 45 degree rigs, worse on the forward rigs, and in yaw: the focal
  lengths end 0.9 to 1.7 px short and the slope of indoor_forward_3 doubles (-1.40 to -3.09 mrad/s).
  - Likely reason: to an estimator that turns, a focal length and a gyroscope scale are one thing, and U30 shows
    the gyroscope 0.24 to 0.47 % off about the vertical on the four indoor forward flights that turn. With the
    focal length fixed the images hold the scale.
- **U33, subsets** (`CALINT`, a list of parameter indices; 2,3 are the principal point of the fisheye model).
  Principal point and distortion without the focal lengths: 0.0189 against 0.0123 deg/m on indoor_forward_3 (the
  distortion can act as a focal length). Principal point alone: the same cx as with everything free (-2.304
  against -2.308), most of the gain, and the forward flights as they were.
- **Decision.** `CAL=r0t0r1t1i0i1 CALINT=2,3`, with `BAWZ` of 4.10. All sixteen: 0.534 % / 0.0201 to 0.448 % /
  0.0154; the indoor 45 degree rig 0.588 % / 0.0312 to 0.376 % / 0.0158; the indoor forward rig 0.504 % to 0.535 %.
- **U34, is the state measuring the camera?** The principal points and the rotation states before and after, per
  sequence:

  | rig | first camera, cx | what the rotation states give back |
  |---|---|---|
  | indoor 45 degrees | -1.2 to -2.5 px on all six; two groups that agree among themselves (2, 4, 9 and 12, 13, 14) | 3.5 to 9 mrad about the second axis |
  | outdoor forward | -1.2 to -1.7 px on its three | 4 to 6 mrad |
  | indoor forward | below 1 px, the sign changing from flight to flight | no pattern |

  On two rigs the state measures something that repeats; on the third it is a freedom and costs a little.
- **U35, which of the two changes costs where** (each alone on three flights): no single one. On
  indoor_forward_10 both cost; on indoor_forward_6 only the walk; outdoors each gains and both gain most.
- **Left.** The estimate still turns 0.5 to 1.8 mrad/s too fast on this rig; the gyroscope matrix as states on
  the indoor forward rig overcorrects (the scale about the vertical goes to -0.7 % and the estimate turns 2.3
  mrad/s too little where it turned 1.5 too much).
- **What it rests on.** The decision: runs against the ground truth, on all sixteen, one profile for all rigs
  (a profile per rig would score better and was not taken). The diagnosis: the repeat of the principal point
  between flights of one day, which needs no ground truth.
- **For a tool.** Three reports carry over.
  - The per-length split into yaw and tilt, with the slope of `posyaw.py`: says "a rate error about the
    vertical". Needs ground truth.
  - `gyroyaw.py`: clears or convicts the gyroscope. Needs the attitude of a reference, and a rest before and
    after the flight.
  - A table of the calibration states at the end of a run over the recordings of one rig (U34): a rotation
    state several sigma from its prior, the same on every recording, says the calibration is asked to absorb
    something; an intrinsic state that repeats within a day says what. Needs nothing.
  - The formal sigma of such a state (0.02 px) is no guide; the spread between flights is.

### 4.10 The vertical accelerometer bias (U36 to U39)

- **U36, the bias states of every run** (the last line, and the z bias every 300th line): on the 45 degree rig
  the z bias starts at +0.1 to +0.4 m/s2 and falls through the flight; the forward rig is within 0.08.
- **U37, is it in the samples (`restnorm.awk`).** The norm of the accelerometer's mean in the quietest second of
  the first 40 s: 9.74 to 10.20 m/s2 from one recording day to another, the board level. indoor_45_9 has +0.4
  m/s2 against g. And after the landing the norm is lower than before on each of the nine sequences that come to
  rest, by 0.03 to 0.15 m/s2, by 0.38 on indoor_45_9 (`restbias.awk`, `restacc.awk`).
- **U38, the bias in flight against the ground truth (`accbias_t.py <sequence> [<trajectory>] [window s]`).** The
  specific force from the ground truth as in U15, in windows of 6 s: the mean of the difference to the
  accelerometer, per axis, next to the estimator's bias.
  - Showed: on indoor_45_9 the z bias falls from +0.45 to +0.15 m/s2 from one window to the next, shortly after
    the take-off, and stays; the estimate goes from +0.40 to +0.36 over the whole flight. The walk of 2e-4
    allows 0.001 m/s2 in that time. indoor_45_2 the same in smaller (+0.17 to +0.02).
  - The windows scatter by 0.1 m/s2 and single ones are wrong where the ground truth is: only a trend counts.
- **U39, a walk for the z axis alone (`BAWZ`).**

  | setting | four indoor 45 flights | indoor_45_9 |
  |---|---|---|
  | profile | 0.578 % / 0.0325 | 0.895 % |
  | `BAWZ=1e-2` | 0.535 % / 0.0335 | 0.635 % |
  | `BAWZ=3e-2` | | 0.634 % |
  | `BA0=0.1` (a prior that can hold 0.4 m/s2) | 0.576 % / 0.0323 | 0.867 % |

  A looser walk on all three axes had been the worse setting outdoors (4.5); the two runs queued for it here
  did not finish. The yaw slope is untouched (-4.25 to -4.29 mrad/s on
  indoor_45_14): the two faults of this rig are separate.
- **Cost.** Where the bias does not move the estimate of it then follows the manoeuvres by up to 0.1 m/s2:
  indoor_forward_6 0.693 % to 0.738 %, indoor_forward_10 0.418 % to 0.480 %.
- **Limits.** `BAWZ` is the sensor's z axis, vertical only because the board is level. The cause (the board
  cooling in the propellers' air) is a presumption.
- **For a tool.** U37 needs nothing and is the detector: the accelerometer's norm at rest against g, before and
  after the flight. A difference of 0.1 m/s2 or more between the two rests says the bias moves during the flight
  faster than a walk tuned for a steady sensor allows.

### 4.11 After a shock (U40)

- **Why.** The height at the end of some runs is tens of metres below the floor.
- **U40.** Per run: length, path, largest speed, height in each of the last seconds, next to where the ground
  truth ends and to the largest inertial samples. A collision or a rough landing (accelerometer above 100 m/s2,
  gyroscope above 25 rad/s) ends the estimate: the height runs away until the motors stop. Both profiles alike.
  On every public sequence the ground truth ends before the first such sample.
- **Decision.** None in the code; a limit in the report.
- **For a tool.** The first sample above a shock threshold, per recording, is one line; a run or at least its
  evaluation should end there.

### 4.12 The preparation of the tracks without looking ahead (U41 to U46)

Four things looked at the whole recording before its first frame was tracked: the stereo refit (4.3), the masks
(4.6), the first frame (the quietest second among the first four) and the last frame (the landing). Each was
replaced after an analysis of its own. The result is in [uzhfpv.md](uzhfpv.md), section 6; here is how each form
was arrived at.

- **U41, the first frame (`quiet.py <mav0> ...`).** The tracker's own measure of a quiet second, for every window
  of 1 s in the first 4 s, in steps of 0.1 s: score = sd(gyroscope) / 0.05 rad/s + sd(accelerometer) / 0.3 m/s2,
  each sd the largest of the three axes. Printed: the first window, the best window, and when the score first
  falls below 0.2, 0.3, 0.5.
  - Showed: the first second scores 0.13 to 0.24 on the 22 recordings and the quietest of the first four 0.13 to
    0.23. A fixed start, `T0=1.2`, with attitude and gyroscope bias from the second before.
  - Verified for this data set, not derived: a recording that does not begin at rest needs another rule (5.5).
- **U42, the last frame.** On one time axis per sequence: the landing found in the inertial samples, the first and
  the last ground-truth stamp, the last image. On indoor_45_12 and _13 the ground truth goes on 4.5 and 3.0 s
  after the landing; the recordings end 0 to 15 s after it. The run goes to the end of the recording (`END=all`).
- **U43, masks as the images come (`srif-track mask --live`).** The sums the mask is made from are kept image by
  image (every fifth one, those in which the scene has moved); a mask is written when 30, 45, 68, ... images are
  in, with the time of its last image. Tabulated per sequence from the estimator's log: when each mask comes and
  how much of the image it takes, against the take-off.
  - Showed: the first mask 10 to 16 s after the first image, 4 to 35 s before the take-off, on all sixteen; 5 to
    40 % of the image at first, and the last one the size of the whole-recording mask (9.6 and 0.8 % on
    outdoor_forward_1).
  - What makes it possible is the walk to the start, which moves the scene against the frame before the flight.
- **U44, a start value for the stereo rotation from the second at rest.** The fit of 4.3 on the 30 images before
  the first frame, written into the tracks file, on outdoor_forward_1: 14.4 and 7.7 mrad about the two weak axes
  where the whole recording gives 2.3 and -1.3; 0.470 % against 0.422 %. The rotation about the baseline alone:
  0.435 % there, and -19.1 mrad on indoor_45_9 where the whole recording gives -4.4. Kalibr's chain as it is:
  0.425 %.
  - Decision: the tracks file keeps the calibration and the estimator's rotation states do the rest; a live fit
    is needed for the tracker's gate only.
  - Read as: a scene at rest and near holds only the rotation about the baseline.
- **U45, the live fit: a trace per frame, and five designs.** `XLDBG` (a trace that was in the tracker while it
  was developed) printed, every tenth frame used: the rotation, the median epipolar distance at the fit and at the
  calibration, and the share of the rows within 1.5 px at each.

  | design | what the trace showed |
  |---|---|
  | every match of every frame into one set of normal equations | outdoor_45_1: 135 and 148 mrad off after the 300 frames at rest; 45 % of the matches within the gate against 88 % |
  | rows only from frames in which the image has moved (median displacement above 5 px), an even sample of 4000, Huber | the indoor 45 degree rig, carried to the start: fits 20 to 50 mrad off whose median distance is still better than the calibration's (1.6 against 6.9 px); 0.2 to 0.6 of the rows within 1.5 px |
  | Tukey's weight (limit 8, 6, 4 px) from the calibration every time; accepted when the rows within 1.5 px are two thirds of those within 4 px | wrong fits pass at 0.68 to 0.76; right ones have 0.79 to 0.97; the even sample keeps the rows of the carry for the whole run |
  | the last 2000 rows; share 0.8; the gate at the last accepted fit | nine fits in ten accepted, and the two weak axes of single fits range over 36 mrad |
  | the median of all accepted fits, axis by axis, from the tenth on; the gate widened by three sigma of their scatter | within 0.5 mrad of the whole-recording fit about the baseline and 1.5 mrad about the other two, on all sixteen |

  - The telling quantity was the share of rows within the gate, not the median distance: false matches that are
    false in the same way (a floor seen from near) pull a median with them.
  - The thresholds (5 px, 2000 rows, 300 rows, 0.8, 10 fits) were read off the traces of five sequences of one rig.
- **U46, nothing reaches back.** A run that stops at the landing against one that goes on: the tracks file of the
  first is the first bytes of the second (`cmp -n`), and the poses are the same in every digit of the 20 state
  columns (the last column of a trajectory is the run time and always differs).
- **Check.** All sixteen: 0.445 % / 0.0154 deg/m against 0.448 % / 0.0154 with the whole recording in hand. Per
  sequence the two differ by a few hundredths of a percent both ways.
- **For a tool.** `quiet.py` and the time-axis table of U42 are two small reports on any new recording: where it
  is at rest, where the ground truth is. The trace of U45 is worth keeping as an option of the tracker: on a new rig
  the share within the gate over time says at once whether a live fit can be trusted before the flight.

## 5. Flight recordings with a far scene (FGI Masala)

Three recordings, `masala_40_4`, `masala_60_4` and `masala_100_4`: a drone looking straight down at ground 40, 60
and 100 m away, 4 m/s, a stereo pair with a 0.30 m baseline at 16 Hz (612 x 512) and an Xsens MTi-680G at 100 Hz.
The analyses are in the order in which they were made. Scores are the position error after a rigid alignment (ATE
se3) unless said; "ratio" is estimated over true distance (below 1: the estimate is short).

### 5.1 Can the data set be run at all (F1)

- **Why.** Three data sets were named; a visual-inertial estimator needs more than images and poses.
- **Reads.** The catalogue record and the file list of each data set, its README files, and one archive listed
  without unpacking it (`zipin.py` lists a zip stored inside a zip).
- **Checks, in this order.** Raw inertial samples at the sensor's rate; intrinsics and the camera-to-IMU
  transformation; a camera fixed to the IMU; one clock or a trigger for camera and IMU; ground truth, its clock and
  its frame; how the files are fetched.
- **Showed.**
  - Masala: 12 ROS 1 bags named `<height m>_<speed m/s>.bag`, `imu.yaml`, two camera files (pinhole with
    radial-tangential distortion, `T_BS`), ground truth `time x y z qx qy qz qw`. Usable.
  - CMU ALTO: the public parts are a competition's subsets, `query.csv` (`easting, northing, altitude, orient_x..w,
    name`) and 500 x 500 images. No inertial samples and no intrinsics.
  - NASA AIRVUE, the drone part: its README says the camera is "mounted on a Movi Pro gimbal" and timed by "a
    smartphone in front of the camera before takeoff". The helicopter bags were never fetched (a daily allowance).
- **Decision.** Masala only ([uzhfpv_flight_summary.md](uzhfpv_flight_summary.md), section 5).
- **For a tool.** A check list, not a program. The first two items decide; the third and fourth are in a README more
  often than in the data.

### 5.2 What the time stamps are (F2, F3)

- **Why.** The first conversion paired a left image with the right image stamped within 2 ms of it, as on UZH-FPV:
  312 of 5180 pairs were lost.
- **Reads.** The bag, with a reader of our own (`tools/rosbag1.py`, standard library only). Every message starts
  with `seq, sec, nsec`; the bag also keeps the time at which each message was recorded.
- **F2, `stamps.py <bag>`: are the stamps sensor times?** Per topic: the sorted differences of consecutive stamps
  (smallest, 1 %, median, 99 %, largest), the number of gaps in the sequence numbers, the median of record time
  minus stamp; right minus left stamp by index, and whether their sequence numbers agree.
  - Showed: the inertial samples of a 100 Hz sensor are 0.2 ms apart in the median and up to 47 ms; the images are
    51 to 74 ms apart; right minus left is -12 to +11 ms; the sequence numbers of all 5180 pairs agree.
  - Read as: stamps of arrival at the host, the samples in bursts. Pairs go by sequence number.
- **F3, `stamps2.py <bag> <cache>`: the regular clock under them.** Model: stamp = time of the sample + a delay
  that is never below its smallest value. With x the sequence number and y the stamp: a straight line by least
  squares, then five times the line through the points within 0.5 ms of the lowest residual. The clock is the line
  moved down to the lowest residual, so no stamp is earlier than its time. To see that the period is constant: the
  lowest residual in each of eight parts of the recording.
  - Showed: sample period 10.000131 ms (105 of 32378 stamps within 0.5 ms of the line), delays 16.6 ms in the
    median and up to 39.6 ms (the 60 m flight); image period 62.500817 ms, delays 1.5 ms in the median and up to
    13 ms; the eight parts within 0.23 ms; **camera period over sample period 6.250000** (6.250005 and 6.250007
    on the other two).
  - Decision: the cameras are triggered from the IMU's clock, so both get regular times (`flight_lib.regular_clock`
    in the converter). What is left unknown is one number, the time between an exposure and the earliest arrival of
    its image against the same for a sample: the converter's `TD` (5.3).
- **Limits.** A sensor of constant rate, and at least a few stamps with the smallest delay. The 0.5 ms band and the
  five passes are fixed in the code. Not explained: the phase of the image clock against the sample clock is 5.1,
  9.8 and 7.1 ms on the three recordings while `TD` is the same.
- **For a tool.** `stamps.py` and `stamps2.py` are that tool for a ROS 1 bag. On another container the input is
  three columns per stream: sequence number, stamp, time of recording. Its verdicts: stamps regular or not; the
  ratio of the periods and how far it is from a ratio of small integers; the delays.

### 5.3 The time offset between camera and IMU (F4)

- **Why.** The unknown left by 5.2. The estimator has a time-offset state, but a recording that needs 18 ms is
  better converted right than left to a state with a prior.
- **Reads.** The tracks file (camera 0: frame times, tracks in normalised coordinates, the camera-to-body rotation
  of its `E` line) and the inertial samples. No ground truth.
- **Computes** (`tools/flight_td.py <tracks> <imu csv> [<first s> <last s>]`), two estimates:
  1. *About the optical axis.* Per pair of consecutive frames with 30 common tracks, the rotation of the similarity
     that maps one set of points onto the other, against the gyroscope's angle about the optical axis between the
     two frame times moved by tau. Tau is scanned from -150 to +150 ms in steps of 1 ms and refined by a parabola.
     Motion over flat ground does not imitate this rotation, which is why it was tried first.
  2. *About the two other axes.* The mean displacement of the tracks near the image centre (within 0.5 in
     normalised coordinates), high-passed by a second difference over three frames so that the motion over the
     ground drops out, against the gyroscope's angle increments about the camera's x and y treated in the same
     way, a 2 x 2 matrix fitted for each tau.
- **Showed.** Estimate 1 on the 60 m flight: -24.4 ms over the whole recording, -21 to -30 ms over its thirds, and
  a flat minimum (0.717 mrad rms at the minimum, 0.735 at 5 ms from it): the drone yaws for 38 s of 312. Estimate
  2: -18.2 ms (100 m; halves -18.2 and -18.1), -17.9 ms (40 m; -17.7 and -18.2), and +6.1 ms left on the 60 m
  flight that had been converted with 24.4. After a conversion with 17.9, 18.3 and 18.2 ms the script finds 0.2,
  0.7 and 0.0 ms.
- **Decision.** `TD` per recording in `get_masala.sh`, 18.1 for any other. A negative tau: the images were taken
  before their time on the rebuilt clock, and the converter subtracts `TD`.
- **Check.** All calibration states, 60 m: 1.954 m with `TD=0`, 1.406 m with 24.4, 1.425 m with 18.3. The 24 ms
  count; the last 6 ms do not show in the score.
- **Limits.** Estimate 2 needs quick roll and pitch (a multirotor) and a scene far enough that translation moves
  the image slowly. Tracks and samples must be on one time base.
- **For a tool.** It is one (`tools/flight_td.py`). What it lacks is a verdict: print the spread over three parts
  of the recording and say which of the two estimates is the sharper (the ratio of the rms at tau = 0 to the rms
  at the minimum: 2.4 for the second estimate here, 1.4 for the first).

### 5.4 The camera model (F5)

- **Why.** The calibration is pinhole with radial-tangential distortion; tracker and estimator have the
  Kannala-Brandt model only.
- **Computes** (`flight_lib.radtan_to_kb`). A grid of pixels every 12 px is unprojected with the file's model
  (fixed-point iteration, kept when the projection returns the pixel within 1e-6), and the eight Kannala-Brandt
  parameters are fitted to those rays by Gauss-Newton from the pinhole values.
- **Showed.** 0.104 px rms, 0.47 px at most (left); 0.037 px rms, 0.19 px at most (right), over 2236 points.
- **Decision.** Accepted; `kb.txt`. `MAXR=420` uses the whole image.
- **Limits.** Where the 0.47 px is was not looked at. A model error of 0.1 px is of the size that matters in 5.8.

### 5.5 Where a run can start (F6)

- **Why.** The estimator's start takes the attitude and the gyroscope bias from a second at rest.
- **Computes.** Mean and standard deviation of the six inertial channels in bins of 5 s (awk), and where the
  ground truth starts after the first image.
- **Showed.** The accelerometer scatters by 0.5 to 2.9 m/s2 from the first sample on and by 0.01 to 0.03 m/s2
  only after the landing: every recording starts in flight. The ground truth starts 10 s (60 m, 100 m) or 0 s
  (40 m) after the first image.
- **Decision.** `T0` at the first ground-truth pose; the tracker with `--zero-bg` (attitude from the accelerometer
  of the second before, no gyroscope bias from it); the estimator's start alignment finds the velocity (accepted
  at frame 20 with a speed of 2.95 m/s).
- **Limits.** One second of accelerometer in flight holds the vehicle's acceleration: the start has a tilt error of
  50 to 70 mrad that takes about a minute to go (5.8).

### 5.6 Scoring, and a first look at the error (F7)

- **Why.** The first run looked sane and the scoring ended with "SVD did not converge".
- **Found by reading** `eval/src/ate.rs`: a pose is scored only where the ground truth around it is less than 0.2 s
  apart, and this ground truth has a pose for every fifth image (every third at 40 m). Hence `srif-eval ate --gap`.
  A second fault: the estimator prints its times with 12 digits, 10 ms at unix time, so only 410 of 1004 poses
  paired within 2 ms. The converter now counts time from a whole second near the start.
- **Computes** (`analyse.py <ground truth> <trajectory>`). Poses paired within 2 ms; alignment without and with
  scale (error, its horizontal and vertical parts, scale); **the scale by part of the flight**, the ratio of the
  distances between poses 20 s apart where the true distance is above 20 m, median per 40 s; and the frame, the
  rotation between the ground truth's attitude and the estimate's, which should be constant.
- **Showed.** First run: 1.954 m rigid, 1.061 m with scale 1.029: most of the error is scale. With all the
  calibration states the ratio falls through the flight, 1.003, 1.006, 1.000, 0.988, 0.979, 0.982, 0.961. The
  frame rotation scatters by 7.4 degrees rms (47 at most).
- **Decision.** Positions only are scored: the convention of the ground truth's orientation is unclear. The falling
  ratio leads to 5.7.
- **For a tool.** The scale by part of the flight is the first thing to print for any run with ground truth; 5.11
  has the later form (`scale_t.py`). A check to add to any scoring: how many ground-truth poses found an estimate.

### 5.7 Which calibration states a far scene holds (F8 to F11)

- **F8, the stereo rotation (tracker log).** The cross-camera matches lie 0.70 px from their epipolar lines in
  the median (quartiles 0.61 0.70 0.84; 97 % within the gate of 1.5 px). A tracks file made with the live fit of
  the stereo rotation (`XLIVE=1`) removes the offset and scores no better (1.563 m against 1.406 m). The
  estimator's own rotation states take it (their difference settles within 4 s). Not used.
- **F9, where the scale comes from.** One camera (`ONECAM=1 PHCAMS=1 PHSTEREO=0 PHXFOLLOW=0`): the distances are
  6.6 % short from the first 40 s on (4.6 m). No calibration states (`CAL=x`): the run diverges when the drone has
  reached its height. So the stereo pair holds the scale, through a stereo rotation that is estimated in flight.
- **F10, the state log.** `STATELOG=<file>` writes per frame `t th0(3) ta0(3) th1(3) ta1(3) ba(3) bg(3)`: the
  corrections of rotation and position of the two cameras, and the biases. Printed every 250th frame as `th0`,
  `th1 - th0` (the stereo rotation), `ta1 - ta0` (the change of the baseline vector), `ba`, `bg`.
  - Showed, all states (`CAL=r0t0r1t1`): the stereo rotation is steady within 0.4 mrad, and the baseline vector
    moves by 37 mm in two components during the flight and comes back after the landing.
- **F11, runs with fewer states**, each with `analyse.py`:

  | `CAL` | 40 m | 60 m | 100 m | ratio at 60 m |
  |---|---|---|---|---|
  | `r0t0r1t1` (rotations and positions) | 0.988 | 1.425 | 2.069 | 0.990 |
  | `r0r1` (rotations) | 0.738 | 0.962 | 1.629 | 1.001 |
  | `r1` (the second camera's rotation) | | 2.235 | | 1.034 |

- **Decision.** `CAL=r0r1`: positions are not states. Chosen on these three flights with their ground truth.
- **What the score hid.** The run with the lowest error has the first camera's rotation state at 81 mrad and an
  accelerometer bias of 0.77 m/s2. Section 5.8 is about that.
- **For a tool.** A report of the state log: per state the range over the run in units of its prior sigma, and
  whether it goes on moving in cruise. A position state that moves by tens of times its prior on a scene of
  constant depth is not observed there.

### 5.8 A camera rotation against the accelerometer bias (F12 to F15)

- **Why.** The best score came with states that cannot be true, and the ground truth has no usable orientation.
- **F12, gravity.** The code's default, 9.81, against the norm of the mean accelerometer after the landing (310
  to 322 s of the 60 m flight): 9.8125. Cleared.
- **F13, the body tilt against the inertial unit's own attitude** (`flight_tilt.py <sequence> <out prefix> <tag>
  ...`). The unit sends its own attitude with every sample; the converter keeps it (`unit_attitude.csv`). Every
  20 s (a second script: every 6 s of the first 100 s): the vertical in body axes from the unit and from the run,
  their difference in x and y (mrad, a tilt, free of yaw), next to the run's `th0` and `ba` from the state log.
  - Showed, rotations free and the file's noise: the tilt is 65 to 78 mrad off, `th0` at 62 to 80 mrad, the bias
    at 0.61 to 0.76 m/s2. g times the tilt is the bias: the three errors cancel in the images and in the
    accelerometer. With the first camera's rotation fixed (`CAL=r1`): the tilt is within a few mrad after 100 s
    and the bias below 0.05 m/s2; the start's error sat in the bias (0.55 m/s2) for a minute and went once the
    drone had yawed by about 100 degrees. That run's scale is 3.4 % long.
- **F14, the baseline from the ground** (`baseline.py <tracks> <ground truth>`). Per frame the median disparity
  of the matches near the image centre against the ground truth's height: D = b / (Z + h0) + c, with b the
  baseline, h0 the height of the first pose above flat ground, c a vergence offset; h0 by search.
  - Showed: 286, 297 and 294 mm against 300.3 calibrated, and 1 m of h0 moves b by 28 to 87 mm. Inconclusive.
    A run with the baseline 10 mm shorter halves the scale error of the `CAL=r1` run and does not close it.
- **F15, do the images see it.** The share of gated observations is 1.08, 1.12 and 1.08 % in the three
  configurations. The log has no residual statistic to compare.
- **Read as.** Looking down at far ground in a gentle flight, a tilt of the body, an opposite tilt of the
  camera-to-IMU rotation and a horizontal bias of g times the angle leave every measurement as it was. The prior
  of a rotation state (3.5 mrad) weighs little against 3.7 million observations, so any small systematic error of
  the images pays for 80 mrad.
- **For a tool.** Where the IMU gives an attitude of its own, `flight_tilt.py` is the check that needs no ground
  truth. Without one: the horizontal accelerometer bias against g times the horizontal part of the first camera's
  rotation state, from the state log alone. Equal and both far from zero is this trade.

### 5.9 The inertial noise (F16)

- **Why.** One camera with nothing free is 7 % short, and the states of 5.8: an IMU that is modelled too noisy
  holds neither scale nor attitude against the images.
- **Reads.** The tracks file's `N` line has the densities of the data set's `imu.yaml` (0.0091 m/s2/sqrt(Hz),
  0.0019 rad/s/sqrt(Hz)); `NA` and `NG` multiply them.
- **Runs.** One camera, nothing free, on the 60 m flight, at 1, 0.3 and 0.1 times the file's noise; then the stereo
  runs at 0.1, with state logs, and F13 on them.
- **Showed.** One camera: the median ratio of F7 is 0.930, 0.957, 0.978; by path length the estimate is 6.9, 3.9
  and 1.2 % short. Stereo at
  0.1 with the rotations free: `th0` stays at 4 to 6 mrad on all three flights, the bias near or below 0.1 m/s2,
  the tilt agrees with the unit's within about 10 mrad after 100 s.
- **Decision.** `NA=0.1 NG=0.1` in `flight.env` with `CAL=r0r1`. It is not the lowest error everywhere (0.917,
  0.967, 1.704 m against 0.738, 0.962, 1.629 m); it is the setting with which the states are physical.
- **What it rests on.** The file's values are 16 times those of the sensor's data sheet: read from the data sheet,
  not measured here. The factor was tried at three values on one flight with its ground truth, accelerometer and
  gyroscope together. In cruise the accelerometer scatters by 0.8 m/s2 per sample (vibration); 5.12 measures what
  that means at low frequency, and it is more than 0.1 times the file's value allows.
- **For a tool.** Two numbers per sensor axis, from the samples alone: the density at rest (a quiet stretch, as
  after the landing here) and the density in flight below a few Hz (`imu_psd.py`, 5.12). The file's value is to be
  compared with both before anything is run. The criterion that needs no ground truth is F13 or its substitute.

### 5.10 How hard the points are to triangulate; lifted points (F17, F18)

- **Why.** Scale errors of percents on ground 40 to 100 m away with a 0.30 m baseline: is it the depth of the points?
- **F17, `parallax.py <tracks> <first s> <last s>`.** Per track of the first camera its life in frames and its
  displacement in the image from first to last observation (in px, focal length 448); per point seen by both
  cameras the distance between its two observations.
  - Showed (60 m flight, 100 to 250 s): 3016 tracks, median life 51 frames, 94 % of the observations in tracks
    longer than 50 frames; displacement 190 px in the median; across the cameras 3.1 px (2.5 to 3.8).
  - Read as: motion gives the depth with ease. What is poor is the depth at a point's first frames: the stereo
    disparity is about 3.4, 2.2 and 1.3 px at 40, 60 and 100 m (baseline x focal length / height), so at 0.3 px a
    pair gives the depth to 13, 19 and 32 %, and a point's first rows are written after 5 frames, 1.2 m of travel.
    What those rows freeze is the scale. These figures are arithmetic, not a measurement.
- **F18, runs that do not freeze the first depth.** Lifted points (`LIFT=2 LROW=1 FEJ=0 RELIN=2`; the code refuses
  them with camera positions, intrinsics or time offsets as states, and accepts `CAL=r0r1`), and without lifting a
  point's first rows after 15 frames instead of 5 (`NR=15`). Each with `analyse.py`.
  - Showed: with lifted points the error after a scale fit falls on all three flights (0.900 to 0.729, 0.962 to
    0.791, 1.340 to 0.869 m), and at 100 m the scale is a steady 3 % long (ratio 1.027 to 1.040 up to 240 s)
    where the default run goes from 1.041 down to 1.006 and up again to 1.023. `NR=15` gives the same 3 % (median
    ratio 1.033). With the file's noise, lifted points do not stop the rotation of 5.8 (`th0` 76 mrad, bias 0.73 m/s2).
  - Decision: not in `flight.env`; kept for a later check. The 3 % at 100 m is real and not an effect of
    linearising early: 5.11 to 5.13.

### 5.11 The scale through a flight (F19 to F21)

- **F19, `scale_t.py <ground truth> <ground below the first pose, m> <trajectory> ...`.** Both paths are read on
  a grid of 5 s; per 30 s the sum of the estimated chords over the sum of the true ones (chords above 5 m), next to
  the height above the ground and the speed. No alignment is needed, and several runs go side by side.
  - Showed, the file's noise: the ratio falls through every flight, by 2 % at 40 m, 5 % at 60 m and 8 % at 100 m.
    At 0.1 times the noise it is within 1 % in cruise at 40 and 60 m. At 100 m it is 1.066 and 1.049 in the first
    minute at height, 1.007 to 1.024 for the rest of the cruise at 95 m, and 0.986 on the way down at 31 m.
  - Read as: at 100 m the error goes with the height more than with time, which is what a fixed error of the stereo
    vergence does. A first guess only: the same 0.1 mrad would give 2 % at 60 m and 0.3 % is seen.
- **F20, `scale_dir.py <ground truth> <trajectory> <t0> <t1>`.** The same ratio by direction of flight in the body
  frame. Every fast chord is along -x of the body: the drone flies nose first, across the baseline, always. No
  information; on a platform that also flies sideways the table would separate a baseline error from a vergence
  error.
- **F21, `stereo_resid.py <tracks> <trajectory> <state log> <ground truth>`.** A direct fit of the stereo geometry:
  every track triangulated from the first camera alone on the estimator's poses, brought to the true scale with
  F19's ratio, predicted into the second camera; the second camera's rotation and position fitted to the
  residuals, jointly and by band of distance.
  - Showed: residuals of 1 px where 0.045 px were wanted. Inconclusive; a baseline error is neither shown nor
    excluded.
- **For a tool.** `scale_t.py` as it is, with the ground's height taken from the data instead of typed. It needs
  ground-truth positions, on any clock within a second.

### 5.12 The stereo vergence, and where the error of the 100 m flight is made (F22 to F27)

"Vergence" is the rotation of the second camera against the first about the axis across the baseline.

- **F22, `verg.py <state log> <t0> <t1> <cruise ratio> <height m>`.** The medians of the rotation states in
  cruise, and the vergence that would have made the scale right: a vergence error dv changes the scale by
  dv x height / baseline, 1 mrad for 27 % at 95 m.
  - Showed: four runs of the 100 m flight whose cruise ratios go from 0.868 to 1.040 all give the same "right"
    vergence within 0.04 mrad. The 3 % is the vergence state 0.10 mrad (0.045 px) off.
  - A correction made later: the difference of the two states is not the rotation of one camera in the other when
    the first camera's state differs between runs. `relrot.py` composes it, log(exp(-th0) R_bc0' R_bc1 exp(th1)),
    and `verg_t.py <tracks> <step s> <state log> ...` prints its component per 30 s. The second-order terms are
    0.05 to 0.2 mrad, as large as the effect looked for.
- **F23, runs on the 100 m flight to find where it is made**, each read with F19 and the state log:

  | run | cruise ratio | says |
  |---|---|---|
  | walk of the rotation states ten times faster (`CALROTRW=0.0316`) | 1.037 to 1.047 | the vergence is not stuck |
  | tracks from 60 s on: the run starts in cruise | 0.861 to 0.902 | in cruise nothing corrects a wrong scale |
  | the 60 m flight's rotations as the start (`CALSET`), also with 0.2 mrad priors | 1.029 to 1.040 | the filter returns to the same vergence |
  | `GRAVITY=9.819` | 1.027 to 1.040 | not gravity |
  | 0.03 times the file's noise | 1.004 to 1.137 | the IMU steers the scale within a minute, and swings it |

- **F24, `climb.py <ground truth> <ground m> <step s> <t end> <tag=trajectory,state log> ...`.** The climb in
  steps of 5 s: height, vertical and horizontal speed, per run the ratio of the step, the vergence state and the
  vergence that would give ratio 1.
  - Showed: the ratio is 1.03 at 27 m already and stays there to 86 m; the vergence state slides from -1.43 to
    -1.78 mrad to agree with that scale at each height.
- **F25, `start_v.py <ground truth> <ground m> <t end> <tag=trajectory,state log> ...`.** Per second from the
  start: the true speed (a line through 1 s of positions) against the filter's velocity state.
  - Showed: a hover at 15.6 m, an acceleration to 3 m/s in 2 s, then the climb. The filter's speed is within 2 %
    in the acceleration and 2 to 5 % high from the second after it.
  - So the error is made in the 10 s before the climb and carried up. An earlier check of the start speed, at
    samples 1.5 s apart, had found it "within about 5 %" and had been read as clearing the start: too coarse for
    an error of 3 %.
- **F26, the accelerometer in flight.**
  - `imu_dv.py <imu> <ground truth> <rest0> <rest1> <a0> <a1>`: the velocity gained from the hover, from the
    accelerometer alone along the vertical that the gyroscope carries on from the hover: 0.983, 0.971 and 0.931
    of the true gain over 4, 5 and 7 s.
  - `imu_psd.py <imu> <t0> <t1>`: the amplitude spectral density of the six channels by band of frequency (Welch,
    segments of 8 s, detrended). In the steady climb of the 100 m flight (21 to 45 s) the accelerometer has 0.03
    to 0.10 m/s2/sqrt(Hz) below 2 Hz and 0.10 to 0.20 from 5 to 50 Hz; the file says 0.0091 and `flight.env`
    assumes 0.00091. The gyroscope has 0.001 to 0.006 rad/s/sqrt(Hz) from 5 to 50 Hz; the file says 0.0019 and
    `flight.env` assumes 0.00019. In cruise the bands below 1 Hz hold the manoeuvres (0.16 to 0.27 m/s2/sqrt(Hz)),
    which is why the climb was taken.
  - Read as: the data sheet describes the sensor, not the sensor on a vibrating frame. With `NA=0.1` the filter
    takes the speed from the accelerometer 40 to 100 times too confidently.
- **F27, `VERGCOV=1` (new, in the estimator).** Each time the sigmas are computed: the sigma of the vergence (of
  the difference of the two states, from their joint covariance), the sigma of the newest frame's speed along the
  velocity, and the correlation of the two.
  - Showed: the filter believes the vergence to 0.09 mrad 1.2 s after its start, 0.017 in the hover and 0.012 at
    the start of the climb, and the speed to 0.1 to 0.5 %. The errors are 0.5 to 0.75 mrad and 3 to 5 %. Each camera's own
    rotation is known to 0.45 to 1.4 mrad only: the difference is what the images hold.
- **Read as.** At 97 m, 1 % of scale is 0.03 mrad of vergence (0.013 px). A speed that is 3 % wrong and believed
  to 0.5 % sets the scale; the vergence, free to walk, follows the scale instead of correcting it.

### 5.13 What was tried against it (F28)

- **Short runs.** The first 1700 frames of the 100 m flight (106 s: the climb and a minute of cruise), cut out of
  the tracks file with awk, two runs in 5 minutes. `cut_sum.py` prints per run: the height gained in the climb
  estimated over true, the cruise path estimated over true, the composed stereo rotation, `th0`, the bias.

  | run | climb | cruise | |
  |---|---|---|---|
  | the settings of `flight.env` | 1.029 | 1.040 | |
  | no walk of the rotation states | 1.019 | 1.034 | the vergence averages; no cure |
  | rotations pinned to the 60 m flight's (`CALSET`, `CALROT=0.001 CALROTRW=0`) | 0.991 | 0.997 | the vergence is the whole story |
  | the noise as measured (`NA=4 NG=1`), rotations free | 1.001 to 1.010 | 1.028 to 1.048 | `th0` runs to 35 to 44 mrad again (5.8) |
  | the same with `CAL=r1` | 1.006 | 1.039 | |
  | and the second camera's rows at weight 0.3 (`W1=0.3`, new) | 1.010 | 1.026 | the best short run |

- **Whole flights.** Pinned to the 60 m flight's rotations the 100 m flight is within 1 to 2 % all the way (1.28 m
  against 1.70 m). The reverse does not hold: the 60 m flight pinned to the 40 m flight's is 2.6 % off (1.67 m).
  The composed rotation is the same within 0.04 mrad on the 60 and 100 m flights and 0.17 mrad different on the
  40 m flight. The candidate `CAL=r1 CALROTRW=0 NA=4 NG=1 W1=0.3` has the best shape on all three (0.56, 0.71,
  0.76 m after a scale fit, against 0.90, 0.96, 1.34 m) and a scale 2 to 3 % long at 40 and 60 m, where its
  vergence starts far off and takes minutes to come in (1.43, 1.57, 0.97 m). More keyframes (`NKF=4`) and more
  retained coupling (`LAT=60`) give the same vergence path.
- **Decision.** `flight.env` stays. `VERGCOV` and `W1` are in the code, off unless set.
- **Not resolved.** The accelerometer alone comes out 2 to 7 % short at the take-off and the filter's speed 2 to
  5 % long. `CAL=x` with `CALSET` gave a scale as with the factory rotations (inferred, not traced in the code).
  The noise as measured is 40 to 100 times the setting that works best on two of the three flights.
- **For a tool.** (1) `imu_psd.py` on a stretch of steady flight, before any run: the low band is the number that
  `NA` stands for. (2) `VERGCOV` next to F25's speed ratio where there is ground truth: a sigma a tenth of the
  error is the finding. (3) The sensitivity, height / baseline per mrad, printed with every result on a stereo
  rig: it says how far a calibration has to be trusted. (4) A prior on the rotation of one camera in the other,
  which the code lacks.

## 6. Checks that a change is safe

Used after every change of code, and worth having as one command.

| check | how | what it caught or showed |
|---|---|---|
| the build reproduces the documented result before anything is changed | the self-test and one documented run | the baseline |
| a new option changes nothing when it is not given | the other data set's tracks file compared byte for byte (`cmp`) with the one made before; the trajectories compared on their first 20 columns (the 21st is the run time) | TUM-VI room1: the same tracks file, and over its full length the same trajectory |
| nothing reaches back in time | a run that stops early against one that goes on: the tracks file of the first is the beginning of the second (`cmp -n`), the poses identical (U46) | the causal preparation |
| the result comes from the commit, not from the working directory | a clean clone of the commit, built as the README says, the sixteen sequences run and compared byte for byte (a `.fpv` line begins with the name of the scored file: compare after it) | reproduced; it shows the commit is complete, on this machine |
| the unit tests and the regression suite | on the clean clone | two single-precision simulations differ from their references; they differ in the same way with the binary of the starting commit, so the machine and not the change. The suite's LaMAria part was not run |
| which change did it | each change alone on the sequences that moved (U35); for a failing reference test, the unchanged binary on the same machine | no single culprit on the indoor forward rig |
| a profile really is what was tested | the installed profile run on one sequence and compared with the candidate's run (after the run has ended: a comparison during it reports a short file) | identical |
| a tag means the same thing | a tag names a run under the profile of its day: when the profile changed, the old runs were renamed (`rel` before the principal points is `old` after) | to keep in mind when reading the folder of runs |

## 7. What was chosen with a ground truth in hand

Every setting below was chosen by scoring runs against the ground truth of the sequences that are then reported.
There is no held-out sequence in either data set; the UZH-FPV test sequences have no public ground truth and
are not scored here.

| setting | chosen on | how many values were tried | how sharp the choice is |
|---|---|---|---|
| `NA=0.03 NG=0.004` | outdoor_forward_1 | 10 pairs | factors of 3 either way cost 0.1 to 0.5 points |
| `BAW=2e-4 BGW=1e-5` | outdoor_forward_1, then four sequences pooled | 8 pairs | neighbours within 0.01 to 0.03 points; the order changes between sequences |
| `BA0=0.03`, start of the run | three outdoor sequences | 3 values, 2 starts | small |
| `CALINT=2,3` | two flights, then two more, then all sixteen | 4 subsets, 2 priors | clear on the 45 degree rigs (0.588 to 0.376 %), a small cost on the indoor forward rig |
| `BAWZ=1e-2` | four indoor 45 degree flights | 2 values | one sequence carries it (0.895 to 0.635 %) |
| thresholds of the live stereo fit | traces of five sequences of one rig | by eye | not swept |
| `T0=1.2` | all 22 recordings, without ground truth | 1 value | not swept |
| Masala `CAL=r0r1` | three flights | 3 subsets, and none | 0.74 to 1.63 m against 0.99 to 2.07 m |
| Masala `NA=0.1 NG=0.1` | one flight (one camera), then three | 3 values, both factors together | chosen for the states, not for the error |
| Masala `TD` | each recording, without ground truth | measured | two estimates 6 ms apart; the sharper one taken |

What this means for another data set: the settings are a starting point of the right order, and the analyses of
sections 4 and 5 are what should be repeated. Where no ground truth exists, the stages A to C of section 2 still
say which of these faults a recording has.

## 8. Tools worth building (a proposal)

Five programs would cover what was done by hand. For each: what it reads, what it prints, the verdicts it can
give with the thresholds this work suggests, and the scripts it would be built from. None exists yet beyond those
scripts.

**1. A report on a recording** (no run, no ground truth). Reads the converted `mav0`.
- The phases: rest, handling, flight, landing, shocks, with times (`tools/uzhfpv_takeoff.awk`, `quiet.py`; the
  thresholds 0.12 and 2.5 m/s2 are those of a small quadrotor and should come from the recording's own
  distribution of the accelerometer's sd).
- The inertial noise: density at rest, density in flight by band, per-sample sd (`imu_psd.py`), next to the
  calibration file's values and their ratio. Verdict: a file more than a few times above the density at rest is
  not the sensor's noise.
- The accelerometer's norm at each rest against g, and the gyroscope's mean at each rest (`restnorm.awk`,
  `restbias.awk`, `restacc.awk`). Verdict: a change of more than 0.1 m/s2 between rests says the bias moves in
  flight; a change of mrad/s in the gyroscope says how stiff its walk may be.
- The stamps: regular or not, the period of each stream, the ratio of the periods, the delays (`stamps.py`,
  `stamps2.py`, which read a ROS 1 bag; the tool needs sequence number, stamp and time of arrival per message).
- Where there is a ground truth: its clock against the IMU's, by position and by orientation, and its span
  against the phases (`gt_clock.py`).

**2. A report on the tracks** (no run, no ground truth). Reads the tracks file and the tracker's log.
- The cross-camera epipolar distances, before and after a fit of the stereo rotation, and the same fit in parts
  of the recording (`xcal.py`; the tracker's own lines). Verdict: quartiles off centre, or under 90 % within
  the gate; and whether the parts agree.
- The masks and their share. The camera-to-IMU time offset with its spread over parts (`tools/flight_td.py`).
- Parallax: the life of tracks, the displacement along a track and across the pair (`parallax.py`), and from the
  second with the baseline and a height the depth uncertainty of a pair. Verdict: how much of the scale the pair
  can hold, and the sensitivity of the scale to the stereo vergence in % per mrad.

**3. A report on a run** (no ground truth). Reads the trajectory, the state log, the estimator's log.
- Every calibration state: its value at the end and its range over the run in units of its prior sigma, and
  whether it goes on moving. Verdict: states beyond 3 sigma; two cameras moving together (the camera-to-IMU
  rotation is being used); positions moving on a scene of one depth.
- The trade of section 5.8 as one number: the horizontal accelerometer bias against g times the first camera's
  rotation state.
- The bias states against the rest values of tool 1, and their swing in the seconds after the take-off.
- Over the recordings of one rig: which states repeat (U34).
- Where the unit gives an attitude: the tilt against it (`flight_tilt.py`).
- Needs from the estimator: the state log as it is; a residual statistic per camera, which the log lacks (F15);
  the believed sigma of chosen combinations of states (`VERGCOV` is one, written for one case).

**4. A report on a run against a ground truth.** Reads the trajectory and the ground truth.
- One line per run (`cmp.sh`): the score, the yaw slope, the mean scale, the vertical bias.
- The score by length, split into yaw and tilt; the scale through the flight with height and speed
  (`scale_t.py`); time shift and along-track error (`poserr.py`); the heading by positions and by attitudes
  (`posyaw.py`, `poslag.py`, `rotdrift.py`).
- The sensors alone against the ground truth: `gyroyaw.py`, `gscale.py`, `accscale.py`, `accbias_t.py`,
  `imu_dv.py`. Each says how far the ground truth can carry the conclusion: `gbias.py` cannot tell a bias from
  an error of the reference below 2 mrad/s, `accbias_t.py` scatters by 0.1 m/s2 per window.
- It must put every pose on the time of its frame first (`exact_t.awk`, `tools/uzhfpv_submit.awk`).

**5. A driver for sweeps.** Takes a list of settings and a set of sequences; runs them two at a time; pools the
score per group and over all (`tables.sh`, `tools/uzhfpv_pool.sh`); prints tool 3's verdicts next to each
score; and for a candidate that goes into a profile, each of its changes alone on the sequences that got worse.
It should refuse to compare runs made on different tracks, which gave one unexplained pair here (3.391 %
against 1.370 % at equal settings).

What the tools cannot replace is the order of section 4.9: clearing the gyroscope before suspecting the camera.
But tool 4's `gyroyaw.py` step and tool 3's table of repeating states are the two measurements that made that
order possible, and both are mechanical.

## 9. The scripts

[drone_analysis/](drone_analysis/README.md) has the 45 scripts of the two investigations, with their arguments,
the analysis each belongs to, and what happened when each was run again for this page:

- 24 gave again the figure that is quoted here, on the stored recordings and runs: among them the check of the
  measure against the reference toolbox, the three measurements of the yaw rate, the gyroscope alone, the clocks
  of the ground truth, the stamp analysis of the bags, the spectral density of the inertial samples, the scale
  through a flight and the table of the short runs.
- 15 ran, with no stored figure compared.
- 5 were not run: one needs a dump that the tracker no longer writes, two read the images of the data set's
  archive, two start estimator runs. One file is a module used by three others.

Already in `tools/`: `uzhfpv_takeoff.awk` (U4), `uzhfpv_submit.awk` (U24), `uzhfpv_pool.sh`, `flight_td.py`
(F4), `flight_lib.py` (the regular clock of F3), `masala_convert.py`, `rosbag1.py`.
