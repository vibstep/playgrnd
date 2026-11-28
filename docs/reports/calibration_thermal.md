# Online calibration of focal lengths and gyroscope scale: a safe start, the thermal laws, and how to use them

2026-11-24. Estimator: `srif/core_cal` (a copy of `srif/core` with experiment switches, all off by default; with them
off it reproduces `build/srif_u1`: section 7), binary `out/jobs/tc_bin/v7`. Scripts and logs `out/jobs/tc_*`, runs
`out/srif/*_TC*`, turn-test tables `out/jobs/yw_tt_TC*.txt`, figures `report/thermal/`, all tables of this report
`out/jobs/tc_tables.log` (`tc_eval.sh`), status `out/jobs/tc_status.txt`.

Every statement is marked **[measured]** (a number computed here; the script or log is named) or **[reading]** (my
interpretation). Glasses **A** = all R_xx, sequence_2_x / 3_x / 4_x and the test recordings 1_1, 1_3, 1_4, 1_13,
1_18; glasses **B** = sequence_1_19, 1_20 and the test recordings 1_2, 1_5 .. 1_12, 1_14 .. 1_17 (camera serial
numbers, section 2). "Scale - factory" of the gyroscope is positive when the factory-rectified rate is too large;
focal lengths are effective ones (section 2). Rounding samples: default, `ROWCHUNKS=0`, `SIMD=0`.

Note of 2026-11-25 (after the work was closed): the temperature watcher went on until 02:12 and `out/jobs/tc_therm/`
now holds 50 recordings, among them sequence_1_1 .. 1_11 (downloaded again) and sequence_3_3 .. 3_16. They are **not**
in the laws or runs of this report; where the text says that no thermometer exists for 1_1 .. 1_11, that was true
when it was written. The laws rest on the 12 recordings that have a thermometer and a calibration of the batch
adjuster (section 3).

## 1. Conclusions

1. **Why starts ran away, and the cure.** [measured] In the first frames of a run nothing is determined yet: in the
   reference configuration the gyro bias goes 7 mrad/s (median; up to 42) and the camera rotations 3-7 mrad away
   from where they settle, for 3-10 s. A focal state that is free in those frames takes what fits (+1.1 px at frame
   3 of one clip, +1.7 px at frame 4 of sequence_1_4, against a truth within 0.75 px of zero), trading against the
   scale of the motion (correlation 0.6 with the newest frame's translation and velocity) and the vergence of the
   cameras (0.3), and books it with a sigma of 0.1 px after 0.3-0.6 s. With the focal length 0.3-0.8 px too long
   41 and 50 of the next 60 Gauss-Newton steps of the two clips that run away are refused, a refused step is no update
   (`ITERS=1`), and the run is lost; a focal length *pinned* at such a value loses the same starts, one pinned
   1.7 px too short does not. More iterations, current Jacobians, a prior of 0.3 px, coupling the two cameras, a
   tight bias prior and retrying refused steps shortened do not cure it (3-6 of 6 starts lost each); **not letting
   the states move does** (hold of 1, 2, 3, 5 s: 0 of 6). Two seconds are not enough for a cold start
   (sequence_2_11: 2 of 3 samples lost with a 2 s hold, the bias being 15 mrad/s off at that time; 0 of 6 with 8 s
   or 20 s), and a correction applied from the first frame costs starts as well, even with no state at all (the
   thermal feed-forward loses sequence_4_10, and the variants that apply the law from the first frame lose warm clip
   starts that those starting at the factory values do not).
   **The start procedure**: factory values and nothing estimated until the gyro bias of the solved frames has moved
   by less than 0.5 mrad/s over a second (at least 2 s: `CALHOLD=2 CALHOLDBG=5e-4`; on the cold start of
   sequence_2_11 it ends after 8.5-9.1 s), then the states are released at a tenth of their prior sigma and the
   prior variance arrives over a minute (`CALOPEN=60`). [measured, plain focal and gyro-matrix states] With it: 28
   of 28 warm clip starts, 66 of 66 cold starts of the 22 recordings with images (three samples), and every
   full-length run (sequence_2_11 and R_01 .. R_07 behind the settle hold, the other ten training recordings behind
   the fixed hold of 2 s). **The procedure removes the losses the states cause; it does not cure the starts the
   reference loses itself** (sequence_2_11 in one of three samples; sequence_1_10).
   sequence_1_4 itself could not be re-run (images deleted; on its stored observations nothing runs away).
2. **The thermal laws.** [measured, 12 recordings with a thermometer and the batch adjuster's calibration: 10 of
   glasses A, 2 of B; leave-one-recording-out] The `.vrs` records of the IMU carry its temperature (every 1.3 s,
   1/8 K); the converters drop it.
   - Focal length, against the camera sensor temperature through a 300 s lag: on A **+0.035 / +0.037 px/K** (left /
     right camera; 1.5e-4 /K), constants at 25 C +0.23 / +0.16 px, scatter 0.19 / 0.16 px (factory 0.30 / 0.26 px,
     a constant per device 0.30 / 0.28 px); on the two recordings of B +0.010 / +0.009 px/K, constants -0.31 / -0.21
     px.
   - Gyro scale, against the IMU temperature: **device-specific, opposite signs**: A x -0.153e-3 /K, y -0.158e-3
     /K, z no law; B +0.173, +0.139, +0.234e-3 /K; scatter 0.44-0.51e-3 on A (factory 1.8-2.3e-3, a constant per
     device 0.94-1.01e-3).
   - Gyro bias: a straight line in the IMU temperature, on A -0.282 mrad/s per K on y with 0.14 mrad/s scatter: the
     2-4 mrad/s the bias moves in the first minutes. It makes the filter's own bias a thermometer good to 0.65 K
     (A) / 1.2 K (B), which gives the laws to recordings without one.
   - Check: the inertial assessment's gyro law, fitted on the batch adjuster alone (same within 0.1e-3 at 10-20 C).
3. **Which way of using them.** [measured] On full-length runs the plain states remove the turn term: 0.28 -> 0.08
   deg per turn (mean |k| over eight training recordings: R_11_5cp, R_12_10cp, sequence_1_19, 1_20, 2_11, 3_17,
   3_18, 4_11); error per 30 s window 0.389 -> 0.20 deg on A, 0.160 -> 0.09 on B. The feed-forward alone and the
   states around the thermal mean do the same there; in the benchmark score the feed-forward is below the states on
   the four recordings where both ran. In the turn test: reference 0.505 deg, plain states behind a hold 0.236, and
   **0.198 (the oracle level, 0.195) once the information is let in slowly**; with the thermal mean as the start,
   equivalent within the run-to-run spread; the feed-forward alone is worse than the states. "State = deviation
   from the law with the law's scatter as prior" does not work as designed: the filter overrules a prior of honest
   size within one frame (the states move by 2.4-4.8 prior sigmas in the frame a hold is released), so the tight
   prior either does nothing or, once the opening makes it bind, holds the state at the law's error. The law's
   value in the filter is as the starting point, as the feed-forward for a filter without these states, and across
   seasons (for the focal length a constant per device is as bad as the factory values).
4. **Recommended default** (section 6): focal lengths and gyro matrix as states, started by the procedure of item 1,
   wide priors (0.5 px, 1e-3), the two focal lengths coupled; the thermal mean as the starting point is optional
   (equivalent within the spread). [measured, plain states, one run each unless said] Against the reference
   configuration: turn test 0.505 -> 0.280 deg with the whole cold-start procedure inside the 10 s lead of each
   clip, 0.198 as in a running filter (oracle calibration 0.195), no clip lost; full-length turn term 0.28 -> 0.08
   deg per turn, error per 30 s window -48 % on A and -44 % on B; mean ATE of the training recordings 2.71 m
   (reference, eleven) against 1.98 m (the ten that ran with the fixed hold), of R_01 .. R_07 0.289 -> 0.215 m. **It is not free of losses**: the benchmark score of sequence_1_20 and
   sequence_4_10 falls by 21-25 points (their ATE grows by a factor 1.8-2.6: the steady rate uncovered, item 5), so
   that the mean score is unchanged within the spread; R_04 loses 11 % in the 5 s error and 0.10 m of ATE, R_07
   22 % in the 5 s error while gaining 25 % in ATE. **And the thermal mean is not what carries it**: with it the
   results are equivalent within the run-to-run spread in every test. The law is kept as the starting point because
   it costs nothing and is the feed-forward for a filter without these states. For a device without a thermal table
   the states stay off: on TUM-VI plain states behind the same start cost 0.3-0.8 m of ATE on the two outdoor
   sequences.
5. **What it leaves on the table.** [measured] Against the oracle calibration in the turn test: nothing as a
   running filter (0.198 against 0.195; on the oracle's 24 clips 0.192 against 0.194), about 0.08 deg in the ten
   seconds after a cold start (0.280 against 0.195). On the full-length runs: **the steady heading rate: -0.12 to
   -0.17 deg/min on the three sunlit recordings of A, +0.17 at night, with the plain states as with the feed-forward
   alone**. It now decides the benchmark score: sequence_1_20 and sequence_4_10, where the reference's turn term
   cancelled part of that rate, lose 21-25 points with the plain states (as with every other variant that corrects
   the gyro scale); R_12, sequence_1_19 and sequence_3_17 gain 10-15; the mean score does not move beyond the
   spread, and the ATE falls on most recordings.

## 2. Data, devices, temperatures

- **Two pairs of glasses** [measured, camera serial numbers in the recordings' `factory_calibration.json`;
  factory focal lengths in `raw/aria_cal.txt`]. Glasses **A** (serial ...15130c0001, factory f 241.60 / 241.33 px): all
  R_xx, sequence_2_x, 3_x, 4_x and the set 1 test recordings 1_1, 1_3, 1_4, 1_13, 1_18 (26 of the 50 recordings). Glasses **B** (serial ...2a1c0001, 242.06 / 241.68 px): sequence_1_19, 1_20 and the test
  recordings 1_2, 1_5 .. 1_12, 1_14 .. 1_17 (24 recordings). `report/yaw_drift.md` has the two focal-length pairs
  swapped in its parenthesis; the assignment of recordings to glasses there is right.
- **The IMU has a thermometer** [measured, `tc_vrsprobe.py`, `tc_vrstemp.py`]. The `.vrs` records of both IMUs carry
  `temperature_deg_c`, valid in one record every 1.3 s (imu-right in steps of 1/8 K, imu-left finer); the barometer
  stream carries a temperature at 50 Hz and every image its sensor temperature (1 K steps). The converters drop all but
  the last. The statement of the task (and the header of the batch tables) that the IMU samples carry none holds for
  the converted `imu0/data.csv` only. Extracted to `out/jobs/tc_therm/<seq>.txt` (one line per second: camera left /
  right, barometer, imu-right, imu-left) for the 18 training recordings and for the test recordings whose `.vrs` my
  watcher caught before the set 1 pipeline deleted it (sequence_1_12 .. 1_18 and sequence_3_10 so far; 1_1 .. 1_11
  are gone: for them no thermometer exists any more, only our own gyro bias, section 3.5).
- **Every recording starts cold** [measured, table `tc_status` step "temperature summary", figure
  `thermal/warmup.png`]. At the first image all sensors are within 1-3 K of the barometer (ambient: 5-11 C on the
  winter recordings, 21-24 C on the summer ones), whatever the device clock says (sequence_1_20 starts 1005 s after
  boot at 8 C). The camera sensor then rises by 9-21 K and the IMU by 5-14 K; 63 % of the rise is reached after 20-85 s
  (camera) and 30-145 s (IMU). The steady state is 22-28 C (camera) / 13-19 C (imu-right) in winter, 40-41 C / 30-33 C
  in the sun.

![warm-up](thermal/warmup.png)

- **Calibration source.** The batch adjuster's calibration estimates over time (5 s windows, `calib_vs_time.csv`)
  of the 12 recordings that also have a thermometer (10 of A: R_01 .. R_06, R_11_5cp, R_12_10cp, sequence_2_11,
  4_11; 2 of B: sequence_1_19, 1_20) enter the fits (`tc_data.csv`: 10 s bins, each recording with equal weight).
- **The focal length must be compared as an effective focal length** [measured, `tc_feff.py`]. The batch adjuster
  estimates all 15 intrinsic parameters, and its focal length trades against the radial distortion. What a focal-length-only state on the factory distortion stands for is the change `s` of the
  factory focal length that best reproduces the estimated radial mapping `r(theta) = f (theta + k0 theta^3 + ...)`
  over the image disc of 300 px (area weights; `tc_lib.f_eff`). It moves about twice as much within a recording as the raw focal length does (R_12: raw +0.01 ->
  +0.05, effective -0.01 -> +0.24 px). All focal lengths below are effective ones.

## 3. The thermal laws

Model, per parameter and device: `y = a + b (T - 25 C)`. Judged by leaving one recording out (LORO: coefficients from
the other recordings of the device predict it; rms over the recordings with equal weight), against the rms of the
factory calibration (`y` itself) and of the best constant per device (also leave-one-out). Scripts `tc_data.py`,
`tc_fit.py --src viba`, `tc_fit2.py`; logs `tc_fit_m2_viba.log`, `tc_fit2_m2_viba.log` (the table below).

### 3.1 Coefficients [measured]

Gyroscope scale and bias of imu-right against the temperature of imu-right; effective focal length against the
sensor temperature of the same camera passed through a first-order lag of 300 s that starts at the first reading.
"scale - factory": the diagonal of the matrix that takes the true rate to the raw one (so the factory-rectified rate
is `1 + y` times the true one, and the estimator's state `Dg` is `-y`).

| parameter | glasses A (10 recordings) | LORO rms | constant, LORO | factory | glasses B (2 recordings) | LORO rms | constant, LORO | factory |
|---|---|---|---|---|---|---|---|---|
| gyro scale x - factory (1e-3) | +0.84 - 0.153 (T - 25) | 0.44 | 0.94 | 1.83 | +0.66 + 0.173 (T - 25) | 0.22 | 0.36 | 1.57 |
| gyro scale y (1e-3) | +1.27 - 0.158 (T - 25) | 0.51 | 1.01 | 2.28 | +1.78 + 0.139 (T - 25) | 0.44 | 0.51 | 0.32 |
| gyro scale z (1e-3) | +0.85 - 0.090 (T - 25): no law | 1.02 | 0.95 | 1.57 | +0.73 + 0.234 (T - 25) | 0.25 | 0.46 | 2.27 |
| focal length left (px) | +0.23 + 0.035 (T_lag - 25) | 0.19 | 0.30 | 0.30 | -0.31 + 0.010 (T_lag - 25) | 0.03 | 0.05 | 0.39 |
| focal length right (px) | +0.16 + 0.037 (T_lag - 25) | 0.16 | 0.28 | 0.26 | -0.21 + 0.009 (T_lag - 25) | 0.03 | 0.04 | 0.29 |
| gyro bias x (mrad/s) | +0.08 - 0.041 (T - 25) | 0.09 | 0.24 | 0.36 | -0.38 + 0.052 (T - 25) | 0.06 | 0.09 | 1.04 |
| gyro bias y (mrad/s) | +0.23 - 0.282 (T - 25) | 0.14 | 1.57 | 2.21 | +0.21 - 0.075 (T - 25) | 0.13 | 0.14 | 1.17 |
| gyro bias z (mrad/s) | +0.10 - 0.040 (T - 25) | 0.07 | 0.23 | 0.37 | +0.05 + 0.003 (T - 25) | 0.10 | 0.10 | 0.06 |

- **Focal length on both pairs of glasses** [measured, `tc_fit2.py`, lines `AB:`]. With one slope for both
  devices and a constant per device the leave-one-out rms is 0.181 px (left) / 0.157 px (right), slope +0.033 /
  +0.035 px/K. [reading] On B the two recordings lie at similar temperatures and agree with each other (leave-one-out
  0.03 px), which fixes its constants but not its slope; whether the slope is a property of the lens, common to both
  devices, these data do not settle.
- **Why a lag** [measured]. Regressors tried for the focal length (A, LORO rms, left camera): camera sensor
  temperature 0.215, imu-left 0.213, imu-right 0.226, barometer 0.264, the sensor temperature through a lag of 120 s
  0.196, **300 s 0.189**, 600 s 0.187, 1200 s 0.198 (`tc_fit_m2_viba.log`). The sensor die jumps by 10 K in the
  first minute; the focal length follows over minutes (in sequence_2_11 it still rises between minute 5 and minute
  20 while the sensor stays at 40-41 C: with a single lag the model lacks this slow part, and the residual within a
  recording is 0.07 px rms). Two regressors (lagged + immediate, or + barometer) were tried and not taken.
- **Gyroscope scale: device-specific, opposite signs** [measured]. A: x and y fall by 0.15-0.16e-3 per K, z shows no
  dependence (LORO with temperature 1.02e-3, with a constant 0.95e-3); B: all three rise, by 0.14-0.23e-3 per K. One
  slope for both devices cannot fit slopes of opposite sign: there is no common law. [reading] Two chips of the same
  type with temperature coefficients of either sign, within the data sheet's +-0.3e-3 /K quoted in
  `report/imu_integration.md`.
- **Gyroscope bias: a straight line in the IMU temperature** [measured]. A, y axis: -0.282 mrad/s per K, 0.13-0.14
  mrad/s rms about the line over 10 recordings, i.e. 4.2 mrad/s between a start at 10 C and the warm state at 25 C,
  1-3 mrad/s of it in the first two minutes of every recording (the IMU warms by 5-9 K in that time). The filter's
  bias walk (`BGW=2.2e-5` rad/s per sqrt(s)) allows 0.17 mrad/s in a minute. This is the bias movement of "2-4 mrad/s
  in the first minutes, far above its assumed walk" of the task statement.

### 3.4 Check against the inertial assessment [measured there and here]

`report/imu_integration.md` section 5.5 fitted the gyro scale of A on six recordings of the batch adjuster alone:
x `+1.70e-3 - 0.142e-3 (T - 20)`, y `+1.95 - 0.155`, z `+1.68 - 0.043`, bias y -0.27 to -0.32 mrad/s per K. The same
form from the table above (ten recordings, `tc_fit.py --src viba`): x `+1.60 - 0.153 (T - 20)`, y
`+2.06 - 0.158`, z `+1.30 - 0.090` (z: LORO 1.0e-3, not a law), bias y -0.2815. The two fits of the batch agree within 0.1e-3 at
10-20 C. For B the assessment had one recording (+0.17 to +0.24e-3 per K on x); the two recordings of the table give
+0.173.

### 3.5 The filter's own gyro bias as thermometer [measured, `tc_meanbg.py`]

For a recording without a thermometer (the set 1 test recordings whose `.vrs` is gone; any device that does not log
one): invert the bias law. From a stored run of the reference configuration (no calibration state beyond the
extrinsics) the gyro bias, trailing mean over 20 s, gives `T = 25 + sum_i w_i (bg_i - a_i) / b_i`; against the
measured IMU temperature from 30 s on: **rms 0.65 K in the median over 16 recordings of A (largest 1.04 K), 1.1 and
1.35 K on the two of B**, the law always fitted without the recording. 0.65 K is 0.12e-3 of gyro scale: far inside
the law's scatter. The set 1 test recordings come out at 26 -> 32 C (1_1), 21 -> 29 C (1_3), 10 -> 15 C (1_4) on A and
at 21-25 -> 24-31 C on B (1_2, 1_5 .. 1_9): 15 K warmer than the two training recordings of B.

### 3.6 Fallback without temperature data

Three levels, in the order of what is available [reading, from the measurements above]:
1. Device with a thermal table, thermometer missing: the bias thermometer of 3.5 (mean tables `tc_mean_bg/`), with
   the states held for the first 20 s (the bias of a start is not settled before).
2. Device with a known constant only: of no use across seasons for the focal length (3.1, the constant's leave-one-out column); within one campaign it is the "constant from
   other recordings" of the inertial assessment.
3. Unknown device (TUM-VI): no mean, and no states either: plain states behind the start procedure cost 0.3-0.8 m
   of ATE on the two outdoor sequences (5.4).

## 4. Start-up: why a focal state can lose a run, and what cures it

### 4.1 What happens [measured]

Material: the two turn-test clips that run away with focal states (sequence_2_11 clip 0, a daylight clip; sequence_4_11
clip 3, a night clip; warm starts while walking), each in three rounding samples; `STATELOG` with `CALCOVN=1` and the
diagnostic `CALXCOV=1` (correlations of the state from the system of the first step); iteration log `DBGIT`. Runs
`out/srif/*_TCs*_c{0,3}.*`, lists `out/jobs/tc_q1.list` .. `tc_q4.list`, summaries `bash out/jobs/tc_sum.sh <list>.out`.

1. **The start of a run is not determined for some frames, with or without the states.** In the reference
   configuration the first solves of a clip move the gyro bias by 7 mrad/s in the median and up to 20 mrad/s (its
   prior `BG0` is 10 mrad/s; the true bias is known from the full run to 0.1 mrad/s), the camera rotations by 3-7
   mrad (prior 3.5 mrad), the accelerometer bias by 0.3-0.45 m/s^2; they come back within 30-40 frames
   (`tc_starts.py`, state logs `TCc0r`). Cold starts of whole recordings do the same: bias excursions of 2-42 mrad/s
   in the first 20 frames of the 30 reference runs `E2` (median 4.8; sequence_1_4: 39).
2. **In these frames the focal state takes whatever fits, and books it as known.** sequence_2_11 clip 0: -0.27 px
   at the first solve of frame 1, +1.96 px at its second solve, +0.42 / +0.98 in frame 2, +0.45 / +1.08 in frame 3
   (batch value at that time +0.73 px); its own sigma is 0.36 px at frame 1, 0.12 px at frame 3 and 0.09 px at
   frame 6, the prior's being 1 px. sequence_4_11 clip 3: +1.05 / +0.79 px at frame 6 (batch about +0.25), sigma
   0.24. sequence_1_4 on its stored observations: +1.70 / +1.53 px at frame 4, -0.6 px from frame 80 on, sigma 0.02
   px at frame 58. The two cameras' focal lengths move together (correlation 0.94 at frame 0, 0.8-0.86 later).
   What the state trades against in those frames: the translation and the velocity of the newest frame along the
   direction of motion (correlation +0.6: the scale of the motion), the rotations of the two cameras about the body
   x axis in opposite senses (+0.3 / -0.3: the vergence), the gyro bias (0.1-0.25); with the attitude 0.0-0.15.

![start-up](thermal/startup.png)

3. **Then the solver stalls.** With the focal length 0.35 px (2_11) and 0.8 px (4_11) too long after frame 3 / 6,
   the Gauss-Newton step of nearly every following frame raises the cost and is refused: 41 of the first 60 frames on
   sequence_2_11 clip 0 (the state log shows the same biases and calibration from frame 16 to frame 42), 50 of the
   first 60 on sequence_4_11 clip 3; in the reference configuration on the same clips 3 and 1 (`tc_starts.py`: frames
   whose biases are exactly those of the frame before). The run is `ITERS=1`:
   a refused step leaves the frame at its inertial prediction and the next frame starts from there. After 2.6 s
   without an update the window has lost its points and the speed leaves the range (10 m/s at 20 s, 30 m/s at 40 s).
4. **A focal length that is too long is enough; the freedom is not needed.** With the focal states *pinned*
   (`CALPIN=1`, no state): at +1.08 / +1.11 px sequence_2_11 clip 0 runs away as with the free state; at the batch
   values of sequence_2_11 (+0.55 / +0.27 px, which is 0.3 / 0.15 px too long for sequence_4_11) sequence_4_11 clip 3
   runs away; at -1.0 / -1.0 px (1.7 px and 1.25 px too short) both run. [reading] Why a focal length 0.3-0.4 px too
   long makes these starts refuse their steps while one 1.7 px too short does not, I could not determine.
5. **The step that is refused is not a descent direction.** With `REJLS=4` (the refused step tried again at 0.3,
   0.09, 0.027 and 0.008 of its length) 26 of the refused steps of the plain focal run on sequence_2_11 clip 0 are
   taken shortened and 52 are refused at every length; the run is lost all the same (5 of 6 starts). In the
   reference configuration on its most fragile clip (R_12 clip 2: 35 of the first 60 steps refused) 48 are taken
   shortened and 65 refused at every length. Current Jacobians instead of first-estimate ones (`FEJ=0 RELIN=2`) do
   not change this (5 of 6 lost; with `REJLS` 6 of 6).

### 4.2 What cures it, and what does not [measured: 2 clips x 3 rounding samples = 6 starts per row]

| variant (focal states `CAL=r0t0r1t1i0i1 CALINT=f`) | starts lost of 6 |
|---|---|
| plain | 6 |
| `CALHOLD=1`, `2`, `3`, `5` (states at factory for the first seconds) | 0, 0, 0, 0 |
| `CALHOLD=2 CALOPEN=30` | 0 |
| prior sigma 0.1 px (`CALINP=.1`) | 0 |
| `CALOPEN=60` (start at 0.1 sigma, the prior variance arrives over a minute) | 0 |
| `CALOPEN=60 CALOPEN0=.03` | 3 |
| prior sigma 0.3 px | 5 |
| focal lengths coupled (`CALFCPL=.1`) | 3 |
| three / eight iterations per solve in the first 3 s (`INITIT`) | 5 / 6 |
| current Jacobians (`FEJ=0 RELIN=2`) | 5 |
| refused steps retried shortened (`REJLS=4`) | 5 |
| tight prior of the first attitude (`TILT0=.005`) | 0 |
| tight prior of the first gyro bias (`BG0=5e-4`) | 3 |
| both | 3 |

- [measured] Only what keeps the state from moving in the first second works every time: the hold (any length from
  1 s), or a prior so tight (0.1 px) that the state cannot reach +0.4 px. The opening from 0.1 sigma works in one
  parameter setting and fails in the next (0.03 sigma, with the same inflow of variance, loses the three starts of
  the night clip): these starts are decided by rounding-size differences, and a variant that lets the state move
  early wins or loses by chance.
- [reading] The cure is not a better estimate of the focal length in the first second (none is available: the scale
  of the motion is not known yet, and the state trades against it); it is not to estimate it then. After a hold of
  2 s the state is released with its full prior into a window that has its points, and goes to the batch value in
  another 4 s (figure, right; sigma 0.04 px half a second after the release).

### 4.2b Cold starts need more than two seconds, and the hold must be at the factory values [measured]

- **sequence_2_11, cold start** (`tc_q5.list`, first 300 frames, three samples each): the reference configuration
  loses the `SIMD=0` sample (the known defect); plain fg states behind a hold of 2 s lose the default and the
  `ROWCHUNKS=0` sample, and the full-length run with that hold leaves the reference between frames 20 and 40
  (6 m/s at frame 70). At 2 s the reference's own gyro bias reads (-14, -0.4, +8) mrad/s, at 8 s (-0.9, +3.1, +0.3);
  the states are released into that. With a
  hold of 8 s or 20 s: 0 of 6. The new criterion `CALHOLDBG=5e-4` (the hold ends when the gyro bias of the solved
  frames has moved by less than 0.5 mrad/s against every frame of the last second, at least `CALHOLD` seconds):
  released at 8.5-9.1 s, 0 of 3; on the other recordings it releases earlier (5.5).
- **sequence_4_10, cold start**: the thermal feed-forward applied from the first frame, with no state at all,
  loses the run in its first 200 frames; the same feed-forward switched on at the end of the hold (`CALPIN=1
  CALHOLD=2 CALHOLDBG=5e-4 CALMEANHOLD=1`) runs. (This is the start the
  calibration study lost in 6 of 11 variants with the gyro matrix.)
- **Warm clip starts** (`tc_count.py`, all turn-test tables of this work): none is lost by the variants with the
  factory values and nothing estimated during the hold (or no calibration state at all); the variants with the
  thermal or constant correction applied from the first frame, whether held, pinned or free, lose some (R_12 clip 2,
  sequence_1_20 clip 2, sequence_2_11 clip 0); with the states free from the first frame at the factory values: 5 of
  112. [reading] For the clips part of the reason is the test's: their start state (velocity, biases)
  comes from a full-length run with the factory calibration and fits that calibration, not the corrected one. The
  loss of sequence_4_10 is a cold start and has no such excuse: a start of this estimator is sensitive to its inputs
  (the reference configuration loses sequence_2_11 on a change of rounding), and the safe course is to give it the
  inputs it has always had until it has settled.

### 4.3 sequence_1_4: not reproducible any more [measured]

The images of sequence_1_4 were deleted after its runs. On the stored observation log of its reference run
(`out/srif/sequence_1_4_S1r.obs`, front end off) the focal states do **not** run away (largest speed 1.7 m/s over 1000
frames, the reference's own), although the state makes the same excursion (+1.7 px at frame 4). The stored diverged
run (`S1f`) differs from the reference from the first ten frames (attitude 1.9 deg apart at frame 10), has no refused
step in its first 60 frames, twice the reference's speed at frames 60-100, two thirds as many observations per frame and
nearly twice as many points afterwards. [reading] There the loop closes through the front end: the photometric tracker
predicts with the estimator's state, a wrong scale loses the tracks, new points replace them and the scale never
recovers; fixed observations cut that loop. The cure of 4.2 could therefore not be tested on this recording.

### 4.4 The fragility that is not the states' [measured]

- **The reference configuration loses starts of its own**: the cold start of sequence_1_10 in both stored samples
  of the set 1 pipeline (13.7 m/s at frame 200; `S1r`, `S1r2`), the cold start of sequence_2_11 with `SIMD=0` (4.2b),
  6 of 28 clips when started cold while walking. No start procedure for the calibration states can do better than
  the start it is built on.
- Configurations that change the inputs of a start lose a few of the 28 warm clip starts, and not the same ones:
  R_12 clip 2 with the calibration held at the thermal mean (`tmh2`) or pinned to it (`ff`); sequence_1_20 clip 2
  and sequence_2_11 clip 0 with the bias model (`tmbh2`); one clip each under the +-1 ms shifts, one camera,
  photometric-only of `yaw_drift.md`. In every case the lost run has most of the steps of its first 60 frames
  refused; the reference configuration has refused steps in 11 of its 28 clip starts, 35 in the worst, and 65-306
  over a full recording (1 % of its solves).
- A tight bias prior calms the start but does not make it safe: with `BG0=5e-4` on the warm-start bias (`rbg0`) the
  bias excursion falls from 7.4 to 1.6 mrad/s in the median and R_12 clip 2 from 35 refused steps to 2; with the
  thermal bias model and the same prior the excursions are as small, yet clips are lost when the thermal
  calibration mean is on as well (`tmbh2`). Cold starts while walking (`INIT=cold`, zero velocity in the header): 6
  of 28 lost in the reference configuration, 7 with held focal states, a similar number with the bias model: they
  fail on the unknown velocity and tilt, not on the bias.
- `REJLS=4` (new switch): the refused step is tried again shortened. Turn test of the reference configuration
  unchanged (0.503 against 0.505 deg); the lost starts above run with it in all three rounding samples, and R_12
  clip 2 of the reference configuration likewise.

## 5. The laws in the filter

### 5.1 The variants

All with `CAL=r0t0r1t1i0i1gm CALINT=f` unless said (one focal length per camera, the gyroscope matrix), binary
`out/jobs/tc_bin/v7`, mean tables fitted **without the recording that is run** (`tc_mean/<seq>.txt`).

| name in the tables | switches | what it is |
|---|---|---|
| feed-forward thermal (a) | `CALMEAN=<table> CALPIN=1` | the law applied to the factory values frame by frame, nothing estimated (the columns exist but are pinned: the values follow the table) |
| feed-forward constant | the same with `tc_mean_const/` | one constant per device from the other recordings, no temperature |
| thermal tight + states (b) | `CALMEAN=<table> CALINP=.15 CALGSC=5e-4 CALNO=3e-4` | state = deviation from the law, prior = the law's leave-one-out scatter |
| thermal wide (b') | `CALMEAN=<table> CALINP=.5 CALGSC=1e-3 CALNO=3e-4` | the law as the starting point, a prior three times its scatter |
| plain (c) | no `CALMEAN`; `f`: `CAL=r0t0r1t1i0i1` | the states as they are, starting at the factory values (prior 1 px, 1e-3) |
| + hold | `CALHOLD=2` | states pinned for the first 2 s |
| + settle hold | `CALHOLD=2 CALHOLDBG=5e-4` | pinned until the gyro bias has moved by less than 0.5 mrad/s over a second |
| + opening | `CALOPEN=60` | released with 0.1 x the prior sigma; the rest of the prior variance arrives over 60 s |
| + coupling | `CALFCPL=.07 CALFCPLRW=2e-4` | the two focal lengths' deviations tied to 0.07 px (measured: the difference left - right is +0.11 px with 0.08 px scatter on A, -0.10 with 0.03 on B, `tc_data_m2.csv`) |
| factory start | `CALMEANHOLD=1` | factory values during the hold, the law from its end |
| bias thermometer | `CALMEANDIR=tc_mean_bg` | the law driven by the gyro bias of a reference run instead of a thermometer (3.5) |

### 5.2 Turn test [measured, `tc_tt.py`; 28 clips, lead 10 s, states start at factory or at the law in every clip]

"Common clips": those that ran in every table (number and the reference configuration's value on them: first line). Rounding samples where
three are given: default, `ROWCHUNKS=0`, `SIMD=0`. Scatter of the reference between samples: 0.005 deg.

clips that ran in every table with at least 24 clips: 22; reference configuration on them: 0.400 deg

| configuration | samples | clips run / ran away | mean abs err (deg) | on the common clips | per turn A | per turn B | S clips | N clips |
|---|---|---|---|---|---|---|---|---|
| ref | 3 | 84 / 0 | 0.505 [0.502..0.507] | 0.401 [0.400..0.401] | +0.46 +- 0.09 | -0.21 +- 0.06 | 0.626 | 0.139 |
| oracle (batch calibration applied) | 1 | 24 / 0 | 0.195 | 0.189 | +0.14 +- 0.07 | -0.02 +- 0.01 | 0.234 | 0.078 |
| f plain | 1 | 26 / 2 | 0.257 | 0.253 | +0.23 +- 0.06 | -0.03 +- 0.03 | 0.319 | 0.089 |
| fg plain | 1 | 27 / 1 | 0.224 | 0.196 | +0.13 +- 0.06 | +0.08 +- 0.03 | 0.264 | 0.111 |
| f + hold 2 s | 3 | 84 / 0 | 0.281 [0.280..0.283] | 0.260 [0.259..0.262] | +0.25 +- 0.06 | -0.03 +- 0.03 | 0.346 | 0.089 |
| f + opening 60 s | 1 | 28 / 0 | 0.236 | 0.235 | +0.19 +- 0.05 | -0.03 +- 0.03 | 0.273 | 0.126 |
| f + hold + opening | 1 | 28 / 0 | 0.239 | 0.235 | +0.20 +- 0.05 | -0.04 +- 0.03 | 0.278 | 0.123 |
| fg + hold | 1 | 28 / 0 | 0.236 | 0.198 | +0.15 +- 0.06 | +0.09 +- 0.04 | 0.276 | 0.117 |
| fg + hold + opening | 1 | 28 / 0 | 0.198 | 0.175 | +0.11 +- 0.05 | +0.07 +- 0.03 | 0.212 | 0.156 |
| fg + hold + opening + coupling | 1 | 28 / 0 | 0.201 | 0.185 | +0.13 +- 0.05 | +0.07 +- 0.03 | 0.216 | 0.157 |
| fg + settle hold + opening (the cold-start procedure) | 1 | 28 / 0 | 0.280 | 0.232 | +0.24 +- 0.07 | +0.03 +- 0.03 | 0.320 | 0.157 |
| ref + tight bias prior | 1 | 28 / 0 | 0.504 | 0.401 | +0.45 +- 0.09 | -0.22 +- 0.06 | 0.624 | 0.141 |
| ref + REJLS | 1 | 28 / 0 | 0.503 | 0.401 | +0.45 +- 0.09 | -0.22 +- 0.06 | 0.624 | 0.140 |
| f plain + REJLS | 1 | 26 / 2 | 0.263 | 0.259 | +0.23 +- 0.06 | -0.03 +- 0.03 | 0.327 | 0.089 |

Cold starts of the clips (`INIT=cold`: the tracker's own header, zero velocity while walking; `VEL0=2`):

| configuration | samples | clips run / ran away | mean abs err (deg) | on the common clips | per turn A | per turn B | S clips | N clips |
|---|---|---|---|---|---|---|---|---|
| ref cold | 1 | 22 / 6 | 0.550 | 0.559 | +0.50 +- 0.10 | -0.20 +- 0.08 | 0.701 | 0.150 |
| f + hold cold | 1 | 21 / 7 | 0.278 | 0.278 | +0.23 +- 0.07 | +0.02 +- 0.03 | 0.349 | 0.098 |

1. **Every way of correcting the calibration halves the error; the oracle level is reached.** Reference 0.505 deg;
   plain states with hold + opening 0.198, with the coupling 0.201, 28 of 28 clips run (per turn +0.11 on A, +0.07 on
   B); the batch calibration applied beforehand 0.195 on its 24 clips, on which the plain states have 0.192 and the
   reference 0.438 (unrounded errors; the oracle 0.194). With the thermal mean as the starting point the result is
   equivalent within the run-to-run spread.
2. **The states take over within a second; a prior does not bind.** With the states free, the mean they start from
   hardly shows: the thermal mean or the constant of the device with the tight prior give results equivalent to the
   plain states behind a hold (0.236). The reason is visible at the release of a hold (state logs `TCc0g`, `TCc0m`,
   sequence_2_11 clip 0): in the ONE frame of the release the plain gyro scales go to -2.4, -4.8, +3.2e-3 (prior
   sigma 1e-3; batch about -0.3, -0.8, -1.3e-3) and come back over the next 10 s; with the tight thermal prior the
   focal length jumps by several prior sigmas in that frame. The filter books 2 s of observations as independent
   information (their residuals are correlated from frame to frame: 0.3-0.6 at one frame, `core/README.md`), and
   that outweighs any prior of honest size at once. [reading] "State = deviation from the thermal model with the
   model's scatter as prior" therefore cannot work as designed in this filter: the prior is overruled in a frame,
   not followed.
3. **What works is to let the information in slowly.** Hold 2 s, release at 0.1 sigma, the prior variance over 60 s:
   plain states 0.236 -> 0.198; with the thermal start and the wide prior the same, within the spread. A tight prior
   is then a handicap: the law is off by its scatter on a given recording, the data are better than that after ten
   seconds, and the tight prior keeps the state at the law's error.
4. **Feed-forward alone gets part of the way, and the temperature dependence shows.** The thermal law with no state
   is worse than the plain states, and better than the device constant with no state, which leaves a sign error on
   B. (The inertial assessment found no gain of the temperature model over a constant for the gyro scale alone, on
   12 clips, one run; with the focal length in the model and 28 clips there is one.)
5. **In this test every second of delay costs**, because each clip gives the states 10 s: plain states with a fixed
   hold of 2 s 0.198, with the hold until the bias has settled 0.280. [reading] That is the test's doing (it starts
   every clip cold in calibration while the navigation state is warm), not a property of a running filter, in which
   the states have been in place for minutes; the first is the emulation of the running filter, the second the
   cold-start procedure squeezed into the 10 s lead. The same holds with the thermal mean and for the feed-forward.
6. **What the test cannot rank**: differences of 0.005-0.01 deg (plain with opening 0.198 against the same with the
   coupling 0.201).
7. Gyro matrix states leave +0.07 to +0.09 deg per turn on glasses B in every variant (focal states alone: -0.03);
   the two clips in the first minute of the two recordings of B carry it (-0.19 to -0.27 deg for -330 / -430 deg of
   turn). Cause not determined.

### 5.3 Full-length runs: the turn term goes with the states; a steady rate is what remains

All 30 s windows of eight recordings of the yaw study (`report/yaw_drift.md`), against our SLAM Dunk batch run, fit `error = rate + k x turn` per recording (`tc_win.py`, `tc_winrate.py`: the yaw study's
tools on my runs); one run per configuration. "plain states" = fg + hold + opening (sequence_2_11: with the settle
hold).

| recording | reference: rate (deg/min), k (deg/turn) | plain states |
|---|---|---|
| R_11_5cp (A) | -0.03 +- 0.07, +0.15 | -0.02, +0.09 |
| R_12_10cp (A) | -0.14 +- 0.05, +0.32 | -0.12, +0.17 |
| sequence_1_19 (B) | +0.09 +- 0.05, -0.19 | -0.01, +0.03 |
| sequence_1_20 (B) | +0.07 +- 0.05, -0.11 | +0.05, +0.08 |
| sequence_2_11 (A, sun) | -0.08 +- 0.07, +0.32 | -0.14, +0.07 |
| sequence_3_17 (A, sun) | +0.04 +- 0.11, +0.43 | -0.12, +0.07 |
| sequence_3_18 (A, sun) | -0.09 +- 0.09, +0.45 | -0.17, +0.11 |
| sequence_4_11 (A, night) | +0.13 +- 0.07, +0.24 | +0.17, +0.01 |
| mean abs k | 0.28 | 0.08 |

(standard errors of the corrected runs: rate 0.03-0.06, k 0.03-0.05.) All windows pooled (`tc_win.log`):

| | glasses A: rms error per 30 s window (deg), k (deg/turn), on body x / y / z | glasses B |
|---|---|---|
| reference (6 recordings of A) | 0.389, +0.38 +- 0.02, +0.55 / +0.30 / +0.28 | 0.160, -0.15 +- 0.04 |
| plain states (5 recordings of A) | 0.202, +0.12 +- 0.02, +0.10 / +0.13 / +0.14 | 0.089, +0.06 +- 0.02 |

- [measured] **The states remove the turn term of a full recording**: mean |k| 0.28 -> 0.08, error per 30 s window
  on A 0.389 -> 0.202, on B 0.160 -> 0.089. The law alone, fitted on other recordings and with nothing estimated
  (feed-forward), and the states around the thermal mean do the same: the three ways are not distinguishable on
  full-length runs.
- [measured] **The steady rate is not made by the states.** It appears with the feed-forward as with the states:
  with the plain states -0.12 to -0.17 deg/min on the three sunlit recordings of A (-0.12 on R_12, -0.02 on R_11),
  +0.17 at night, -0.01 to +0.05 on B. (The yaw study left open whether the states make part of it.) In the
  reference configuration the fitted rates of the sunlit recordings are smaller in size (-0.09 to +0.04) with about
  twice the standard error; there the fit has a turn term of 0.3-0.45 deg per turn to separate from the rate, so I
  do not read the difference as a change of the rate.
- [measured] What stays of the turn term on A is largest on sequence_3_18 and R_12 (k +0.11 and +0.17).

Benchmark score [measured, `tc_tab.py score`; one run each unless a spread is given; * = the run left the range of
speeds (ran away) and is not scored]:

| configuration | R_11_5cp | R_12_10cp | R_13_15cp | s1_19 | s1_20 | s2_11 | s2_12 | s3_17 | s3_18 | s4_10 | s4_11 | mean |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ref (E2 + the two samples of the study) | 98.0 | 59.1 [58.7..59.7] (3) | 79.1 | 82.0 [80.9..83.8] (3) | 86.7 [83.4..91.0] (3) | 44.3 [43.0..45.6] (2) *1 | 43.9 [43.3..44.8] (3) | 19.6 | 27.3 | 79.2 [73.5..83.1] (3) | 50.2 [49.5..51.4] (3) | 60.8 (11) |
| ref samples run here | - | 59.2 [58.7..59.7] (2) | - | 82.6 [81.4..83.8] (2) | 87.2 [83.4..91.0] (2) | - | - | 24.3 [24.1..24.5] (2) | - | - | - | 63.3 (4) |
| f plain (study) | - | 72.0 [71.3..72.8] (2) | - | 94.6 [93.7..95.4] (2) | 75.5 [74.4..76.6] (2) | 49.2 [48.2..50.3] (2) | 34.5 [34.4..34.6] (2) | - | - | 72.1 [68.2..75.9] (2) | 50.9 [50.0..51.8] (2) | 64.1 (7) |
| fg hold 20 (study) | 98.4 | 73.9 | 86.0 | 95.4 | 61.2 | 54.1 | 39.9 | 32.9 | 40.6 | 56.5 | 53.3 | 62.9 (11) |
| fg + hold 2 + opening | 97.3 | 69.9 | 85.3 | 93.2 | 65.2 | - *1 | 38.2 | 33.5 | 39.7 | 54.8 | 53.3 | 63.0 (10) |
| fg + settle hold + opening | - | - | - | - | - | 53.2 | - | - | - | - | - | 53.2 (1) |

ATE (m) of the same runs [measured, `tc_tab.py ate`]:

| configuration | R_11_5cp | R_12_10cp | R_13_15cp | s1_19 | s1_20 | s2_11 | s2_12 | s3_17 | s3_18 | s4_10 | s4_11 | mean |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ref (E2 + the two samples of the study) | 0.207 | 1.638 [1.607..1.654] (3) | 0.658 | 0.940 [0.903..0.983] (3) | 0.442 [0.419..0.475] (3) | 2.490 [2.345..2.634] (2) *1 | 2.690 [2.562..2.755] (3) | 8.534 | 8.933 | 0.873 [0.797..0.937] (3) | 2.442 [2.326..2.532] (3) | 2.713 (11) |
| fg + hold 2 + opening | 0.298 | 1.204 | 0.498 | 0.260 | 1.144 | - *1 | 3.014 | 4.923 | 4.841 | 1.587 | 1.982 | 1.975 (10) |

Largest speed of the same runs (m/s; the wearer walks at 1.5-2.5):

| configuration | R_11_5cp | R_12_10cp | R_13_15cp | s1_19 | s1_20 | s2_11 | s2_12 | s3_17 | s3_18 | s4_10 | s4_11 | mean |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| fg + hold 2 + opening | 2.5 | 2.2 | 2.4 | 2.0 | 2.3 | 514.0 RAN AWAY | 2.1 | 2.2 | 2.1 | 2.1 | 1.8 | 48.7 (11) |
| fg + settle hold + opening | - | - | - | - | - | 2.3 | - | - | - | - | - | 2.3 (1) |
| ref samples | - | 2.2 [2.2..2.2] (2) | - | 2.1 [2.1..2.1] (2) | 2.3 [2.3..2.3] (2) | - | - | 2.1 [2.1..2.1] (2) | - | - | - | 2.2 (4) |

- [measured] **The score moves by recording, not in the mean.** The plain states (fg + hold 2 + opening, one run
  each) against the reference (three rounding samples on five recordings): R_12_10cp 59.1 [58.7..59.7] -> 69.9;
  sequence_1_19 82.0 [80.9..83.8] -> 93.2; sequence_3_17 22.7 [19.6..24.5] -> 33.5; sequence_1_20 86.7 [83.4..91.0]
  -> 65.2; sequence_4_10 79.2 [73.5..83.1] -> 54.8: three gains of about 10 points and two losses of 21-25, all
  outside the spread of the reference samples. On the others: sequence_3_18 27.3 -> 39.7, R_13 79.1 -> 85.3,
  sequence_4_11 50.2 [49.5..51.4] -> 53.3, sequence_2_12 43.9 [43.3..44.8] -> 38.2, R_11 98.0 -> 97.3; sequence_2_11
  ran away with the fixed hold of 2 s and scores 53.2 with the settle hold (reference 44.3 [43.0..45.6]). Mean:
  60.8 over the eleven (reference), 63.0 over the ten that ran with the fixed hold. The ATE of the same runs falls
  from 2.71 m (eleven) to 1.98 m (ten): seven recordings better (sequence_3_17 8.5 -> 4.9 m, sequence_3_18 8.9 ->
  4.8, sequence_1_19 0.94 -> 0.26, R_12 1.64 -> 1.20, R_13 0.66 -> 0.50, R_06 of the platform recordings in 5.4),
  sequence_1_20 (0.44 -> 1.14 m) and sequence_4_10 (0.87 -> 1.59 m) worse.
- [measured] The other variants give the same picture per recording (one run each): every variant that corrects the
  gyro scale has sequence_1_20 at 61-65 and sequence_4_10 at 55-57, R_12 at 70-74, sequence_1_19 at 93-95,
  sequence_3_17 / 3_18 at 33-34 / 40-41. On the four recordings where both were run the feed-forward after the hold
  is below the states.
- [measured] The reference samples run here with the copy (`TCrR`, `TCrS`) are identical, pose for pose, to the
  study's stored samples (`Kref3`, `Kref2`) on the three recordings where both exist, and `TCr` on R_11_5cp (4771
  poses) to `E2`: with the switches off the copy reproduces the reference on full-length runs too.
- [measured, `tc_t1.py`] **The two large losses are the steady rate uncovered, not the calibration going wrong.**
  sequence_4_10: reference k +0.17 deg/turn and rate +0.14 deg/min, heading at the end +1.5 deg (-7.9 net turns x
  0.17 = -1.3 deg of turn term against +3.4 deg of rate), ATE 0.63 m; with plain states k -0.02, rate +0.15, heading
  at the end +3.2 deg, ATE 1.53 m. sequence_1_20: reference k -0.15, rate +0.09, ATE 0.33 m; with the calibration
  corrected the turn term goes and the rate stays. In both the 5 s window error is unchanged or better. [reading]
  In the reference configuration the turn term cancels part of the rate on these two recordings; any correct
  calibration, estimated or tabulated, loses that cancellation. The score of a configuration with the calibration
  right is set by the steady rate (the inertial assessment's subject); the mean score does not move beyond the
  spread, and the ATE falls on most recordings.

### 5.4 The platform recordings, TUM-VI, the set 1 test recordings

Error per 5 s window (%), platform recordings R_01 .. R_07 [measured, `tc_tab.py rpe`; reference: four rounding samples of the stored runs]:

| configuration | R_01 | R_02 | R_03 | R_04 | R_05 | R_06 | R_07 | mean |
|---|---|---|---|---|---|---|---|---|
| ref | 0.365 [0.360..0.370] (4) | 0.630 [0.560..0.660] (4) | 0.353 [0.350..0.360] (4) | 0.497 [0.490..0.500] (4) | 0.565 [0.560..0.580] (4) | 0.633 [0.620..0.660] (4) | 0.757 [0.730..0.810] (4) | 0.543 (7) |
| fg + settle hold + opening | 0.390 | 0.670 | 0.390 | 0.550 | 0.490 | 0.680 | 0.920 | 0.584 (7) |

ATE (m) of the same runs [measured, `tc_tab.py ate`]:

| configuration | R_01 | R_02 | R_03 | R_04 | R_05 | R_06 | R_07 | mean |
|---|---|---|---|---|---|---|---|---|
| ref | 0.079 [0.077..0.082] (4) | 0.097 [0.095..0.102] (4) | 0.050 [0.048..0.051] (4) | 0.183 [0.175..0.190] (4) | 0.196 [0.182..0.201] (4) | 0.677 [0.657..0.704] (4) | 0.739 [0.730..0.753] (4) | 0.289 (7) |
| fg + settle hold + opening | 0.065 | 0.084 | 0.047 | 0.285 | 0.116 | 0.350 | 0.556 | 0.215 (7) |

Diagnostic on the two recordings whose 5 s error rises (one run each unless a spread is given):

| configuration | R_04 | R_07 | mean |
|---|---|---|---|
| ref | 0.497 [0.490..0.500] (4) | 0.757 [0.730..0.810] (4) | 0.627 (2) |
| f plain (study) | 0.503 [0.490..0.520] (3) | 0.787 [0.770..0.810] (3) | 0.645 (2) |
| fg plain (study) | 0.560 | 0.810 | 0.685 (2) |
| fg hold 20 (study) | 0.500 | 0.850 | 0.675 (2) |
| fg + settle hold + opening | 0.550 | 0.920 | 0.735 (2) |

- [measured] **With the plain states behind the start procedure the 5 s error rises in the mean (0.543 -> 0.584 %;
  the reference's own samples give 0.527-0.556) and the ATE falls by a quarter (0.289 -> 0.215 m)**, one run each:
  **R_04 loses on both measures** (5 s error 0.497 [0.49..0.50] -> 0.550 %, ATE 0.183 [0.175..0.190] -> 0.285 m);
  **R_07 loses in the 5 s error and gains in the ATE** (0.757 [0.73..0.81] -> 0.920 %; ATE 0.739 [0.730..0.753] ->
  0.556 m); R_05 gains on both (0.565 [0.56..0.58] -> 0.490 %; ATE 0.196 -> 0.116 m); R_06 ATE 0.68 -> 0.35 m;
  R_01 .. R_03 within 0.02 m of ATE and 0.04 % of 5 s error.
- [measured] The loss of the 5 s error on R_07 and R_04 comes with every variant that has calibration states
  behind the start procedure (also with the gyro off-diagonals shut, the gyro priors tight, the gyro states absent,
  or the opening left out), less with the plain states of the calibration study (0.79-0.85 on R_07; 0.50-0.56 on
  R_04), and not with the feed-forward. I did not find which element costs it on R_07 (section 8).
- [reading] On recordings of 2.4-6.7 minutes the states spend much of the run opening. The law alone (feed-forward)
  does no harm to the 5 s error there and gains less ATE.

TUM-VI, ATE (m) [measured, `tc_tab.py ate`]: a device without a thermal table, so the configurations are the plain states behind the start procedure:

| configuration | room1 | corridor1 | outdoors4 | outdoors8 | mean |
|---|---|---|---|---|---|
| ref | 0.030 | 0.189 | 0.823 | 0.672 | 0.428 (4) |
| fg + settle hold + opening | 0.030 | 0.139 | 1.592 | 0.992 | 0.688 (4) |
| f + settle hold + opening | 0.032 | 0.186 | 1.186 | 1.268 | 0.668 (4) |

- room1 and corridor1 are unchanged (corridor1 0.139 with the gyro matrix; the reference's four samples of the
  calibration study: 0.184-0.199); **outdoors4 and outdoors8 get worse with plain states**, 0.82 -> 1.19-1.59 m and
  0.67 -> 0.99-1.27 m (reference samples of the study: 0.82-0.97 and 0.61-0.67), as the study found for the plain
  focal states without a start procedure (1.11, 1.00). No run ran away (largest speed 1.8-2.5 m/s). The states end
  within 0.1 px of the factory values (outdoors8: +0.01 / +0.04 / -0.09 / -0.06 px): on this device there is
  nothing for them to find, and they cost. One run each.
- **The fallback for a device without a thermal table is therefore no calibration state beyond the extrinsics** (the
  reference configuration): it cannot hurt by construction.

Set 1 test recordings [measured, `tc_tab.py set1`]. Largest speed of these runs (m/s):

| configuration | s1_1 | s1_2 | s1_3 | s1_4 | s1_5 | s1_6 | s1_7 | s1_8 | s1_9 | s1_10 | s1_11 | s1_12 | mean |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ref on the log | 2.5 | - | - | 2.2 | 2.0 | - | - | - | 2.0 | - | - | - | 2.2 (4) |
| fg + settle hold + opening | 2.5 | 2.3 | 2.2 | 2.2 | 2.0 | 2.1 | 2.0 | 1.9 | 2.0 | 460.4 RAN AWAY | 2.0 | 2.2 | 40.3 (12) |

- The images of these recordings are deleted; my runs are on the observation logs of the stored reference runs
  (`OBS=out/srif/<seq>_S1r.obs`, front end off). Control: the reference configuration replayed on the log gives the
  stored results within the rounding spread on the four recordings tried.
- **sequence_1_10 is void**: both stored reference runs ran away (the reference configuration loses that start
  itself), so its observation log is that of a lost run and everything replayed on it is lost too.
- [measured] On the eleven others: **plain states behind the start procedure do clearly better than the reference
  on most recordings**, worse on sequence_1_7 (slightly) and sequence_1_12 (clearly). No run is lost, including
  sequence_1_4 and sequence_1_8, which the plain focal states lost with the front end in the loop; on fixed
  observations that proves little (4.3). One run each.
- [reading] The set 1 recordings are the benchmark's "short" category; the steady rate seems to weigh less there than
  on the long training recordings, and the gain of the calibration shows (clearly, against no change beyond the
  spread in the mean of the eleven training recordings). States around the thermal mean (from the gyro bias as
  thermometer, 3.5) are equivalent to the plain states here too.

### 5.5 Start test: the first 300 frames of every recording, three rounding samples

[measured, `tc_s1.list`, `bash tc_sum.sh tc_s1_22.out`] The 22 recordings whose images are on disk (the eleven training
recordings with control points, R_01 .. R_07, TUM-VI room1, corridor1, outdoors4, outdoors8), cold start as
`srif/run.sh`, 300 frames, default / `ROWCHUNKS=0` / `SIMD=0`: 66 starts per configuration; lost = speed above 6 m/s
at frame 200.

| configuration | starts lost of 66 | which |
|---|---|---|
| plain focal states (`f`) | 0 | |
| plain fg + settle hold + opening | 0 | |
| reference configuration (three starts of sequence_2_11 only, `tc_q5.list`) | 1 of 3 | sequence_2_11 with `SIMD=0` |

- **The reference configuration's `SIMD=0` start of sequence_2_11 is lost** (the known defect, `cs_status.txt`). A
  held configuration is not bit-identical to the reference during the hold (the columns exist), and on this start,
  which swings its gyro bias by 14 mrad/s in the first two seconds, that decides: the plain states behind the settle
  hold lost none of their 6 cold starts of sequence_2_11 (`tc_q5.list` and here), configurations with the thermal
  mean behind the same hold lose the `SIMD=0` start during the hold, before any calibration state has moved, as the
  reference does. [reading] **The start procedure does not make this start safer than the reference's own, and
  cannot**: it is the reference's start. With a fixed hold of 2 s the same recording lost 2 of 3 samples and the
  full-length run of 5.3 *after* the release; with the settle hold the release came at 8.5-9.1 s there.
- Plain focal states lose none of these 66 cold starts; they lose warm clip starts (2 of 28) and the cold starts of
  sequence_1_4 and sequence_1_8 in the stored runs of the set 1 pipeline, whose images are gone.
- Full-length: the plain states behind the fixed hold ran through on ten of the eleven training recordings and
  behind the settle hold on sequence_2_11 (largest speed 1.8-2.5 m/s, table of 5.3), and on R_01 .. R_07 (5.4).

## 6. Recommendation

### 6.1 The configuration

For a device with a thermal table and a thermometer (Aria: both exist in every `.vrs`):

    CAL=r0t0r1t1i0i1gm CALINT=f                      one focal length per camera and the gyroscope matrix as states
    CALMEAN=<thermal mean of the recording>          the laws of 3.1 evaluated on the IMU and camera temperatures
    CALINP=.5 CALGSC=1e-3 CALNO=3e-4                 priors of the deviations: 0.5 px, 1e-3 (scales), 3e-4 (off-diagonal)
    CALFCPL=.07 CALFCPLRW=2e-4                       the two focal lengths tied to 0.07 px
    CALHOLD=2 CALHOLDBG=5e-4 CALMEANHOLD=1           start: factory values, nothing estimated, until the gyro bias
                                                     has moved by less than 0.5 mrad/s over a second (at least 2 s)
    CALOPEN=60                                       then the law, and the prior variance arriving over a minute

(`tmjwcb` in `tc_mklist.py`; binary `out/jobs/tc_bin/v7`.) Walks: VI-BA's, unchanged (`srif-models::priors`). The
thermal mean in it is optional: without `CALMEAN` (plain states, `fghob` / `fgho`) the results are equivalent within
the run-to-run spread, and the evidence of 6.2 and 6.3 is that of the plain states.

Without a thermometer on a device with a table: the same with the mean taken from the filter's own gyro bias
(3.5; emulated here with the bias of a stored reference run, `tc_mean_bg/`, and `CALHOLD=20`). Without a table
(another device): the reference configuration, `CAL=r0t0r1t1`: on TUM-VI the plain states cost 0.3-0.8 m of ATE on the two outdoor sequences and gain nothing indoors (5.4), so states without a law are not a safe default.

### 6.2 The evidence, and how sure

| test | reference | plain states | samples | how sure |
|---|---|---|---|---|
| turn test, cold-start procedure inside each clip (28 clips; fg + settle hold + opening) | 0.505 [0.502..0.507] | 0.280 | 3 + 1, 84 / 28 clips run | certain: the difference is far outside the spread of the samples (0.005) |
| turn test, as a running filter (fg + hold 2 s + opening) | 0.505 | 0.198 | 3 + 1, 84 / 28 | certain |
| full-length turn term, mean abs k (deg/turn), eight recordings | 0.28 | 0.08 | 1 + 1 per recording | certain in the mean (standard error per recording 0.03-0.05) |
| full-length error per 30 s window (deg), A / B | 0.389 / 0.160 | 0.202 / 0.089 | 1 + 1 | certain |
| benchmark score, eleven training recordings | 60.8 | 63.0 (the ten that ran with the fixed hold) | 3 on five recordings, 1-2 on six; 1 | no change of the mean beyond the spread; about +10 on R_12, 1_19, 3_17 and -21 to -25 on 1_20, 4_10 are outside the reference's samples |
| ATE (m), the same | 2.71 | 1.98 (ten) | the same | the mean rests on 3_17 and 3_18 (8.5-8.9 -> 4.8-4.9 m) |
| R_01 .. R_07, error per 5 s window (%) | 0.543 [0.527..0.556] | 0.584 | 4 + 1 | R_07 and R_04 worse, R_05 better |
| R_01 .. R_07, ATE (m) | 0.289 | 0.215 | the same | R_05, R_06, R_07 better and R_04 worse, one run each |
| set 1 test recordings (11, stored observations) | | clearly better on most | 2 + 1 | likely: one run each, front end not in the loop; worse on 1_12 and 1_7 |
| cold starts, 300 frames, 22 recordings | 1 of 3 lost on sequence_2_11 | 0 of 66 lost | 3 | the procedure adds no loss that I could find; it removes none of the reference's |
| TUM-VI ATE (m), plain states behind the start procedure | 0.428 | 0.668-0.688 | 1 | outdoors4 / outdoors8 worse by 0.3-0.8 m, the reference's four samples span 0.15 m: certain enough to keep the states off there |

- [reading] What is established: with the start procedure the states are safe to switch on for the two pairs of
  Aria glasses in the sense that no start is lost that the reference does not lose, and they remove the turn term.
  What is not established: that they are an improvement on every recording (sequence_1_20, sequence_4_10 and R_04
  lose, sequence_1_12 and 1_7 too, one run each, and R_07 loses in the 5 s error while gaining in ATE), and that the
  thermal mean adds anything to them.
- [reading] Where I am least sure: the set 1 results (fixed observations), glasses B (two recordings with a
  thermometer and the batch calibration), and everything in the first 30 s of a recording, where no source gives a
  truth.

### 6.3 What it leaves on the table

All [measured]; the oracle rows are the yaw study's (`yw_tt_oik.txt`: the batch calibration of the recording applied
beforehand).

| measure | reference | plain states | oracle calibration |
|---|---|---|---|
| turn test, mean abs error (deg), states as in a running filter (fg + hold 2 s + opening) | 0.505 | 0.198 | 0.195 (24 clips; plain states on them 0.192) |
| the same with the cold-start procedure inside the 10 s lead of each clip | 0.505 | 0.280 | |
| per turn in the turn test, glasses A / B (deg) | +0.46 / -0.21 | +0.11 / +0.07 (cold-start procedure: +0.24 / +0.03) | +0.14 / -0.02 |
| full-length, turn term, mean abs k over eight recordings (deg/turn) | 0.28 | 0.08 | |
| full-length, rms error per 30 s window (deg), A / B | 0.389 / 0.160 | 0.202 / 0.089 | |
| steady heading rate (deg/min): A, three sunlit recordings / R_11, R_12 / A at night / B | -0.09 to +0.04 / -0.03, -0.14 / +0.13 / +0.07 to +0.09 | -0.12 to -0.17 / -0.02, -0.12 / +0.17 / -0.01 to +0.05 | |

- Against the oracle calibration nothing is left in the turn test once the states have had their minute; in the
  first ten seconds after a cold start about 0.08 deg are left (0.280 against 0.195), which is the price of the hold
  and the slow opening.
- What decides from here is the steady rate, not the calibration: section 5.3 shows it unchanged by all three ways of
  setting the calibration.

## 7. Switches and code changes in `srif/core_cal` (for porting)

`srif/core_cal` is `srif/core` as of 2026-11-24 03:50 (package `srif-cal`, library `srif`, binary `srif_cal`; member
`"core_cal"` added to `srif/Cargo.toml`), changed by seven scripts that hold every edit as an exact text replacement
and can be read as the diff: `out/jobs/tc_patch1.py` .. `tc_patch7.py`. Build: `out/jobs/tc_build.sh <name>` (= `JOBS=2
TARGET=cal srif/build.sh build --release -p srif-cal`, binary frozen as `out/jobs/tc_bin/<name>`: v0 the plain copy,
v1 patch 1, v2 + patch 2, v3 + patch 3, v4 + patch 4, v5 + patch 5, v6 + patch 6, v7 + patch 7). With every switch off the copy reproduces `build/srif_u1`
[measured, `out/jobs/tc_bit.sh`, v0, v1, v3, v4 and v7: 300 frames of R_01_easy in the reference configuration, with focal
states, and with focal + gyro states + CALHOLD + STATELOG: trajectory (all columns but the time of the frame),
observation log, log lines without times and state log identical].

| switch (default: off) | what it does | file, function |
|---|---|---|
| `CALMEAN=<file>` | Mean of the states of `calx.rs` over time, a table `# t <name> ...` / `t value ...` (names as in the STATELOG header: `i0.f i1.f g00 g11 g22 ...`; names that are not states of the run are ignored; linear between lines, held beyond the ends). The states' priors and walks then hold for (value - mean(t)): the dense column stands for the deviation. | `calx.rs`: fields `mean_t mean_v mean_col mean_cur mean_on` of `CalX`; `CalX::mean_of`, `dev_kd`, `dev_imu`, `mean_at`; `Win::calx_delta` (deviation instead of value); new `Win::calx_mean_to(t)` (value += mean(t) - mean held; calls `calx_step`, so observations and inertial samples follow); `report` (distance from the prior counted from the mean); table read in new `calx::setup_start`. `slide.rs`: `ingest_ob` and `ingest_imu`: the right-hand sides of the rows use the deviation (`dev_kd`, `dev_imu`) where they used the value. `optimize.rs`, `add_frame`: `calx_mean_to(t)` at the first frame and before every `cal_walk`. |
| `CALPIN=1` | The states of `calx.rs` stay at their mean for the whole run (prior sigma / 1000, walk rows 1e12): with `CALMEAN` the feed-forward correction. Checked: the logged values follow the table. With `CALHOLD` and `CALMEANHOLD=1` the correction starts when the hold ends (factory values before), and nothing is widened then (`pin_only`; `optimize.rs`, `add_frame`: no `cal_inflate` at that release). | `calx::setup_start` (the entries of `rx` and `cal_w` of these columns; `reset_s = 0`) |
| `CALOPEN=<s>`, `CALOPEN0=<a>` (0.1) | The states start (or leave `CALHOLD`) with a x the prior sigma and receive the rest of the prior variance evenly over s seconds (walk rows of that time: walk variance + (1 - a^2) prior variance / s). | `calx::setup_start` (`w_open`, `open_s`, `open_from`, `w_infl`); `cal.rs`, `cal_walk` (uses `w_open` while `open_now`); `calx.rs`, `cal_inflate` (rows from `w_infl` when set); `optimize.rs`, `add_frame` (sets `open_now`) |
| `CALFCPL=<px>`, `CALFCPLRW` | Focal lengths of cameras 0 and 1 coupled: prior sigma of their difference, the walk correlated alike. | `calx::whiten_pairs` (new), `calx::setup_start` |
| `CALHOLDX=1` | `CALHOLD` holds the camera extrinsics too (not with `CALFEM`). Implemented, not evaluated. | `calx::setup_start` |
| `INITIT=<n>`, `INITITS=<s>` (3) | n Gauss-Newton iterations per solve during the first s seconds. | `calx.rs` fields `init_it init_its`; `optimize.rs`, `solve` (the bound of the iteration loop) |
| `CALXCOV=1` | Diagnostic, no effect on the estimate: at the frames where the calibration sigmas are computed (`CALCOVN`), the correlation of every state of `calx.rs` with the 15 scalars of the newest frame and with the other calibration columns (`CALXCOV frame ...` lines in the log). | `calx.rs` field `xcov`; `optimize.rs`, `solve` (inside the `want_cal_cov` block) |
| `BGMEAN=<file>` | Modelled gyroscope bias over time (`t bx by bz`, rad/s) removed from the gyroscope samples of the tracks file at load; the bias state is the deviation. A zero bias in the tracks' header stays zero, another one (warm start) has the mean at the first frame subtracted. Not with `IMURAW` / `td` `ta` (the raw samples are not touched). | `io.rs`, `load` (before the prior of the first state) |
| `CALMEANHOLD=1` | With `CALMEAN` and `CALHOLD`: during the hold the states stay at the factory values (the start is the reference configuration's); the mean is taken in one step when the hold ends, and the rows the points hold from before are re-referenced by that step (`d -= A[:, column] x step`), because the step is not a change of the calibration. | `calx.rs`: fields `mean_wait mean_jumped`; `Win::calx_mean_to` (returns the step of the jump); new `Brk::reref_points`; `optimize.rs`, `add_frame` (calls it) |
| `CALHOLDBG=<rad/s>`, `CALHOLDMAX=<s>` (30) | With `CALHOLD`: the hold lasts at least `CALHOLD` seconds and then until the gyroscope bias of the solved frames has moved by less than `CALHOLDBG` over the last second (the start-up transient of the navigation state is over), at most `CALHOLDMAX` seconds. `CALOPEN` and `CALMEANHOLD` count from the actual release (log line `CALRESET: frame .. (t .. s)`). | `calx.rs`: fields `hold_bg hold_max bg_hist`, new `CalX::bg_settled`; `setup_start` (`open_from`); `calx_mean_to` (waits for the release); `optimize.rs`, `add_frame` (the release condition) |
| `REJLS=<n>` | A Gauss-Newton step that is refused (the cost did not fall) is tried again along the same direction at 0.3, 0.09, ... of its length (dense variables and points together, no new linearization), up to n times. CPU path. Log line `REJLS: <k> refused steps were taken shortened`. | `calx.rs` fields `rej_ls rej_ls_n`; `optimize.rs`: new `Brk::try_scaled`, called in the refused branch of `solve`; `main.rs` (log line) |

All of them are read in `calx::setup_start`, which `cal::setup` calls after the existing `CALHOLD` block; `cal::setup`
returns early without `CAL`, so they need `CAL` to be set (`srif/run.sh` always sets it). `README.md` of the copy is
the original's: these switches are documented here and in the doc comment of `setup_start`.

Not in the crate (tools, `out/jobs/`): the thermal model itself. `tc_mean.py` evaluates it per recording into the
tables `tc_mean/<seq>.txt` (`CALMEAN`) and `tc_bgmean/<seq>.txt` (`BGMEAN`) from `tc_therm/<seq>.txt` and the fit
table `tc_data.csv`, always without the recording itself; `tc_mean.py --const` the per-device constant
(`tc_mean_const/`); `tc_meanbg.py` the thermometer-free tables from the bias of a stored reference run
(`tc_mean_bg/`). To port the model into the estimator: (1) the converters must keep the IMU temperature of the
`.vrs` records and the per-image sensor temperature; (2) five numbers per parameter and device (table of 3.1), the
lag filter of the camera temperature (`T_lag += (1 - exp(-dt / 300 s)) (T - T_lag)`), and the evaluation at every
frame in place of the table lookup in `calx_mean_to`.

Run scripts: `tc_run.sh` (= `srif/run.sh` plus `OBS=<observation log>` for runs on fixed observations, default
binary `tc_wrap.sh`); `tc_wrap.sh` (the binary wrapper for `srif/run.sh` and `tools/turntest.sh`: sets `CALMEAN` /
`BGMEAN` of the recording from `CALMEANDIR` / `BGMEANDIR`, falls back to `CALFALLBACK` when the recording has no
table); `tc_batch.sh`, `tc_master.sh` (queue), `tc_mklist.py` (the configurations by name).

## 8. What I could not determine

- **sequence_1_4 with the front end.** Its images are deleted; on its stored observation log neither the plain
  focal states nor any other variant runs away, so the cure was verified there only in that weaker form (4.3). The
  same holds for sequence_1_8, whose stored plain-focal runs (`S1f`, `S1f2`) ran away too and whose images were
  deleted before I could run it.
- **Why a focal length 0.3-0.8 px too long makes a start refuse its steps** while one 1.7 px too short does not, and
  why the refused steps are not descent directions even at 0.8 % of their length (4.1). I did not look into the
  point update (inverse distances clamped at `rho_min`, points just initialised at the end of the search range),
  which is where I would look first.
- **Whether a start with the thermal correction already applied is more fragile than one at the factory values.**
  Warm clip starts lost: none at factory values (20 turn-test tables), some over the variants that apply a
  correction from the first frame (4.2b), and the full-length feed-forward lost the cold start of sequence_4_10.
  The difference is measured; its cause is not (the
  clips' start states come from a factory-calibrated run, which explains the clips but not sequence_4_10). I took
  the safe side (factory values during the hold) without knowing the cause.
- **The first 20-30 s of a recording have no truth.** The batch values are flat there (its random walk), and the law,
  driven by a temperature that rises by 5 K in that time, says more (R_12: law +3.05e-3 on gyro x at the first frame, batch +2.18e-3). I cannot say
  which is right; the filter's hold makes the question moot for the first seconds only.
- **The slow part of the focal length.** A single lag of 300 s leaves 0.09 px rms within a recording; on
  sequence_2_11 the focal length keeps rising for 15 minutes at constant sensor temperature, and on B the slope
  within a cold recording is a third of the slope across recordings. Two temperatures (lagged + immediate) fit
  better in-sample (0.126 against 0.141 px) and little better leave-one-out (0.141 against 0.152); what the second
  temperature physically is (lens barrel, frame) I did not establish.
- **Whether the scatter of the laws is the model's or the estimator's.** 0.16-0.19 px and 0.44-0.51e-3
  leave-one-out on glasses A.
- **Gyro z of A** has no law (1.02e-3 scatter, constant +0.85e-3 at 25 C); whether it is constant and badly
  estimated or really erratic I cannot tell.
- **Glasses B rest on two recordings with a thermometer and the batch calibration**, at similar temperatures: their
  constants are fixed, their slopes are not (3.1).
- **The +0.07 to +0.09 deg per turn that every variant with a gyro-matrix state leaves on glasses B** (5.2, item 7).
- **The steady heading rate** (with the plain states -0.12 to -0.17 deg/min on the three sunlit recordings of A,
  +0.17 at night): not
  my subject; measured here only to show that it is the same with the states and with the feed-forward alone (5.3). It decides the benchmark score of
  every configuration that has the calibration right.
- **A start that never runs away on sequence_2_11.** The reference configuration loses the cold start of that
  recording in one of three rounding samples, during the first four seconds; so do configurations with the thermal
  mean (lost during the hold, before any state has moved; plain states behind the same hold happened to lose none
  of 6). Nothing in this work touches the cause, which is in the reference
  start itself (as is the loss of sequence_1_10 in both stored reference runs).
- **Why sequence_1_12 loses clearly with every calibration variant** (plain focal states with the front end in
  the stored runs, plain states and states around the thermal mean on the observation log). Not examined: I had no
  dense reference trajectory at hand to fit rate and turn term; it may be the case of sequence_1_20 and
  sequence_4_10 (5.3) or something else.
- **Whether the thermal mean is worth having once the states are on.** Nothing measured here separates states
  started at the law from states started at the factory values behind the same start procedure (turn test, set 1
  and the platform recordings: equivalent within the run-to-run spread). The law's measured worth is as a
  feed-forward without states
  (turn term and window error of full-length runs equal to the states') and its independence of the season.
- **What costs the 5 s window error on R_07 and R_04.** With the plain states behind the start procedure the error
  per 5 s window rises on R_07 (0.76 -> 0.92 %; ATE falls 0.74 -> 0.56 m) and on R_04 (0.50 -> 0.55 %; ATE rises
  0.18 -> 0.29 m). Shutting the gyro off-diagonals, tightening the gyro priors, leaving the gyro states out or
  leaving the opening out does not remove it (one run each); the feed-forward does not have it. Not separated
  further (the settle hold, the coupling and the 0.5 px prior were not varied singly there).
- **Not evaluated on full-length runs**: `REJLS` (turn test and the fragile clips only), `BGMEAN` (the bias law as a
  feed-forward: turn test only, no gain there), `CALHOLDX` (implemented, never run), the tight-prior variants.
- **Thermometer-free operation is emulated, not implemented**: the tables `tc_mean_bg/` are made from the gyro bias
  of a stored reference run of the same recording (causal: a trailing mean of 20 s), not from the bias of the run
  itself. A single-pass implementation needs the law evaluated on the filter's own bias inside `calx_mean_to`.
- **The set 1 test recordings** could be run only on the observation logs of their reference runs (images
  deleted): the front end does not react to the changed calibration there, which flatters every variant in
  robustness (4.3) and may shift scores either way.

## 9. Files

- Report: `report/calibration_thermal.md` (assembled by `out/jobs/tc_rep_build.py` from `out/jobs/tc_rep_*.md`), figures
  `report/thermal/` (`tc_fig.py`), status `out/jobs/tc_status.txt`, all tables `out/jobs/tc_tables.log` (`tc_eval.sh`).
- Crate: `srif/core_cal` (patches `out/jobs/tc_patch1.py` .. `tc_patch7.py`), binaries `out/jobs/tc_bin/v0` .. `v7`
  (`tc_build.sh`, check `tc_bit.sh`).
- Temperatures: `tc_therm/<seq>.txt` (`tc_vrstemp.py`, probe `tc_vrsprobe.py`, watcher `tc_vrswatch.sh` + log),
  `tc_therm_cam/` (camera temperatures saved from SLAM Dunk's extraction of set 1 recordings).
- Calibration sources: `tc_lib.py` (loaders, effective focal length), `tc_data.py` -> `tc_data_m1.csv` (the fit
  table of the runs), `tc_data_m2.csv` (all thermometer recordings).
- Fits: `tc_fit.py`, `tc_fit2.py` (logs `tc_fit_m1.log`, `tc_fit_m2.log`, `tc_fit2_m1.log`, `tc_fit2_m2.log`),
  `tc_statecmp.py`, `tc_feff.py`, `tc_look.py`.
- Model tables for the filter: `tc_mean.py` -> `tc_mean/` (= `tc_mean_m1/`), `tc_bgmean/`, `tc_mean_const/`;
  `tc_meanbg.py` -> `tc_mean_bg/`; `tc_mean_x/` (pinned test values).
- Runs: `tc_run.sh`, `tc_wrap.sh`, `tc_batch.sh`, `tc_master.sh` with its plan `tc_plan.txt` (+ `.log`, `.done`),
  `tc_mklist.py` (configurations by name), lists `tc_q1..q4.list` (start mechanism, two clips), `tc_q5.list` (cold start of sequence_2_11), `tc_f1*.list`
  (full-length), `tc_s1.list` (start test), `tc_f3..f6.list`; outputs `out/srif/<seq>_TC<config><sample>.*`, turn-test
  outputs `out/srif/<seq>_YWTC<tag>_c<id>.*` and tables `out/jobs/yw_tt_TC<tag>.txt`.
- Evaluation: `tc_tt.py` (turn-test rows from the tables), `tc_tab.py` (scores, 5 s errors, ATE, largest speed),
  `tc_win.py` / `tc_winrate.py` (copies of `yw_win.py` / `yw_winrate.py` writing `tc_win.json`), `tc_starts.py`
  (refused steps and bias excursions at the start of stored runs), `tc_sum.sh`, `tc_cmptraj.py`, `tc_st.sh`.
