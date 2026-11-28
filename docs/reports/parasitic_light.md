# Parasitic light sensitivity of the Aria SLAM cameras as a per-observation time in the estimator (2026-11-24)

Crate `srif/core_pls` (package `srif-pls`, binary `srif_pls`; a copy of `srif/core` of 15:22 with the model as
switches `PLS*`, all off by default; design in its README, section "Parasitic light row time"). Frozen binaries
`out/jobs/pl_bin/` (`v2`: first-order model; `srif_pls_v3`: + smear; `srif_pls_v4`: + inertial samples integrated
around the stamp; `srif_pls_v5`: + cap; `srif_pls_v6`: translation part of the shift only for mature points, the binary of the results; `srif_pls_v7`: + `PLSRHOT`). Scripts and logs `out/jobs/pl_*`, runs `out/srif/*_PL*` (turn test
`*_YWPL*`), status `out/jobs/pl_status.txt`. Physics and earlier measurements: `report/exposure.md` section 9.

Every statement is marked **[measured]** (a number computed here; script or log named) or **[reading]** (my
interpretation). Heading errors are estimate minus reference, positive counter-clockwise from above. "The model" =
`PLS=1` with eps 1/65, t0 1 ms, row time 19.0 us; "control" = `PLS=-1`. Runs are single samples unless said; the
spread between rounding samples is quoted where a difference is read (turn test: 0.02 deg rms per clip, 0.005 deg
on the mean of 28; steady rate +-0.05 deg/min; ATE of a full-length recording: tens of percent).

## 1. Conclusions

1. **The model does what the physics says** [measured, section 3]. Taking `D(row, exposure)` out of every
   observation flattens the row bands of the camera-gyroscope time offset: below 0.1 ms the bottom third of the
   image is 1.5-2.3 ms later than the top third as measured, 0.2-0.6 ms earlier with the model taken out, 3.6-4.9 ms
   later with the sign-flipped control (four camera-recordings, photometric observations, a method that does not
   involve the estimator). In the estimator's own residuals the band difference goes from +0.7..+1.0 ms to
   -0.2..+0.1 ms for corner tracks and photometric points, both cameras, both recordings. The centroid model with
   eps 1/65, t0 1 ms is 10-35 % too strong below 0.1 ms and three times too strong above 0.1 ms and above 80 deg/s
   for the photometric points; a smear model with one measured parameter (the correlation length of a 5 x 5
   patch, 1 to 1.5 px) removes both: every exposure class is then flat within 0.05-0.4 ms.
2. **The hypothesis about the steady heading rate holds in sign and mechanism; the naive size is 5-10 times too
   large** [measured, section 4]. A heading rotation moves the image along stored-image y in both cameras and in
   the same sense (-235 px/s per rad/s), so the delay that grows along the rows stretches clockwise turns and
   compresses counter-clockwise ones: a negative heading rate proportional to the squared head rate. An estimator
   that followed the images alone would turn at -1.8 to -3.5 deg/min on the sunlit recordings; ours shows 0.08 to
   0.17 of that (the gyroscope and the gate hold the rest; not derived), with the predicted sign, linear in the
   model's scale, and following the prediction window by window (correlation +0.5 on sequence_2_11).
3. **Steady rate: the model removes the negative rate of the sunlit recordings of glasses A and nothing else**
   [measured, section 5.2]. Rate test, reference configuration: sunlit stratum +0.33 +- 0.07 deg/min paired against
   the baseline (the same with the thermal law pinned), night 0.00 +- 0.01, glasses B +0.02. Full length, reference
   configuration: sequence_2_11 -0.10 -> +0.19 deg/min, R_12_10cp -0.14 -> 0.00; the difference between the minutes
   below 0.1 ms and the others shrinks to a third in the reference configuration and to zero in the calibrated
   one. What remains is the
   positive rate of every class (+0.1 to +0.2 deg/min), which is not the row time. The smear model lands at the strength 0.65 of the
   steady-rate study's offline removal without having been fitted to any heading result.
4. **Turn test** [measured, section 5.1]: reference configuration 0.506 -> **0.40-0.42 deg**, daylight clips of
   glasses A 0.582 -> **0.38-0.39**, their mean signed error -0.53 -> -0.22..-0.28; night and glasses B unchanged
   with the centroid model. In the calibrated configuration the daylight error of glasses A falls by more than half,
   to the level of glasses B, and its mean signed error to about zero; night and glasses B stay within about twice
   the rounding scatter. The control doubles to triples the daylight error and loses two clips.
5. **Error per 5 s window** [measured, section 5.3; one sample]: in the calibrated configuration lower on the
   recordings with short exposures, unchanged elsewhere; in the reference configuration it moves both ways.
   **Benchmark score: both ways** (reference configuration, the five sunlit recordings: mean 39.0 -> 57.1, from
   45.6 -> 91.4 on sequence_2_11 to 43.5 -> 16.3 on 2_12; the calibrated configuration likewise), because the
   positive rate that remains is no longer partly cancelled. ATE of R_05 .. R_07 is worse for the same reason.
6. **Costs found** [measured]: sequence_4_10 (night) is lost at its start with the model in the calibrated
   configuration unless the start alignment is on; one fragile night clip of the turn test is lost in the
   reference configuration with the smear variant (both rounding samples). In both the model's shifts are
   hundredths of a pixel; I did not find the cause (flagged, sections 5.1, 5.3).
7. **Integration of the inertial samples** (section 6, 7): built as the default (`PLSINT=1`, a port of the idea of
   VI-BA's `RollingShutterData`); against the constant-rate approximation it changes the shifts by 0.02 px rms and
   0.23 px at worst on the fastest clip, and nothing measurable on the turn test (0.390 against 0.389 on the
   daylight clips of glasses A, reference configuration; the same in the calibrated one).
8. **Recommended default** [reading of the above]: off in `srif/core` until two things are settled, on for
   experiments on the heading. The setting to port and to use: `PLS=1 PLSINT=1 PLSSMEARP=1.2 PLSSMEAR=5` (eps 1/65,
   t0 1 ms), together with the calibrated configuration and the start alignment (`VIA=10 VIAT=5 VIAFIT=5`), on
   recordings that have `expo.csv`. For: it is a measured physical effect, the correction flattens the row bands,
   removes the exposure split of the heading rate, cuts the daylight turn-test error of glasses A by a third
   (reference configuration) to more than half (calibrated) and lowers the 5 s error of the sunlit recordings
   (calibrated), and changes nothing at night or on glasses B beyond the scatter.
   Against making it the default today: (a) the lost start of sequence_4_10 and the lost night clip are not
   understood; (b) the benchmark score is not improved on balance while the positive rate remains (it moves by
   tens of points per recording, both ways); (c) every full-length number is one sample. Not as calibration states: eps
   and t0 are barely observable (section 8) and the turn test does not tell 1/50 from 1/100 or 0.5 ms from 2 ms.
9. **How much each judge is accounted for**: of the turn-test error of the daylight clips of glasses A in the
   calibrated configuration, more than half (what is left equals the glasses-B level); of the steady rate of the
   sunlit recordings, all of the negative part (the exposure split) and none of the positive baseline; of the
   score, nothing on balance.

## 2. What was built

- The model as a shift of each observation (`src/pls.rs`): an observation at raw pixel row y of an image with
  exposure t_e is taken at `stamp + PLS x D(y, t_e)`; its predicted image point is the frame's plus the image
  displacement of the point over that time. The displacement comes from the inertial samples integrated around the
  frame's stamp (`src/rs.rs`, `PLSINT=1`, section 7), or to first order from the gyroscope rate and the velocity
  (`PLSINT=0`), or as the mean displacement over the ghost's own interval (`PLSINT=2`). It is evaluated when the
  observation joins its frame and again at the current estimates before every solve and slide; it applies to corner
  tracks and photometric observations alike (the row is that of the measured pixel under the factory model), to the
  host observation as to any other, and each camera uses its own exposure. The photometric front end predicts the
  search place, keeps the host pose and searches the stereo curve with the same per-row times.
- Exposure: `raw/cam{0,1}/expo.csv`, matched to the frames by time. **Coverage [measured]**: present for the 19
  recordings that have a `.vrs` (R_01..R_07, R_11..R_13, sequence_1_19, 1_20, 2_11, 2_12, 3_3, 3_17, 3_18, 4_10,
  4_11), every frame matched in the runs made (the `PLS:` log line); missing for the 21 other recordings of
  `~/data/lamaria` (sequence_1_1 .. 1_18, 3_1, 3_2, 3_10: no `.vrs`, no `expo.csv`): there the model cannot run.
- **Switches off = `build/srif_u2` [measured]** (`out/jobs/pl_bit.sh`, `pl_bit_v1.log` .. `pl_bit_v7.log`): 300
  frames of R_01_easy, images from the `.vrs`, reference configuration and with `CAL=r0t0r1t1i0i1gm CALINT=f
  CALHOLD=2`: trajectory without the wall-time column, observation log and log lines identical, for every frozen
  binary. Full length: `PLS=0` with the diagnostic log on equals the stored reference runs `E2` on sequence_2_11
  and R_12_10cp (trajectories identical; this also shows `.vrs` = PNG and 1 thread = 4). Turn-test clips with the
  switches off equal the stored `ref` and `TCtmhowc` clip runs (sequence_2_11 clip 4, both configurations), so the
  stored baselines and their rounding samples (`ref`, `refR`, `refS`; `TCtmhowc`, `R`, `S`) are used as baselines.
- Unit tests (`build.sh test -p srif-pls --lib pls:: rs::`, 6): the shift against the exactly propagated pose
  (second order: below 0.01 px at 3 ms and 2.5 rad/s), the model's D against `exposure.md`, the smear factor, the
  gyroscope line, the integrated motion against closed forms, and the three ways of the shift against each other at
  a constant rate.

## 3. Does the correction do what the physics says?

Two measurements, on sequence_2_11 and R_12_10cp, with `PLS` = 0, 1, -1.

### 3.1 Independent of the estimator: the method of `ex_tdband.py` on the observations with the model taken out

`out/jobs/pl_tdband.py` [measured; outputs `pl_tdband_<seq>_c<cam>_p.out`, `..._p_sm.out`]: the photometric
observations of the stored reference runs (`out/srif/<seq>_EX0.obs`: pixels as measured), each ray moved back by
`s D(row, t_e)` x (its velocity under the gyroscope's rotation), then per row third of the image the rotation between
consecutive frames from the essential matrix of that band's points against the gyroscope shifted by td (one td per
exposure class, a bias per 30 s). td of the top / middle / bottom third and bottom - top, ms:

| exposure < 0.1 ms | as measured | model taken out (`s = 1`) | control (`s = -1`) | measured / model |
|---|---|---|---|---|
| sequence_2_11 left | +0.96 / +1.66 / +2.46: **+1.49 +- 0.16** | +0.14 / -0.31 / -0.43: **-0.56 +- 0.17** | +3.81 | 0.73 |
| sequence_2_11 right | +1.11 / +1.86 / +3.21: **+2.10 +- 0.10** | +0.06 / -0.22 / -0.15: **-0.21 +- 0.09** | +4.75 | 0.91 |
| R_12_10cp left | +0.81 / +1.55 / +2.40: **+1.60 +- 0.23** | +0.08 / -0.15 / -0.48: **-0.56 +- 0.23** | +3.55 | 0.74 |
| R_12_10cp right | +0.71 / +1.67 / +3.00: **+2.29 +- 0.12** | -0.02 / -0.21 / -0.30: **-0.28 +- 0.12** | +4.89 | 0.89 |

(The left cameras' bottom third holds a quarter to a third as many frame pairs as the right ones'. Figure `pls/pls_fig1_bands.png`.)

| bottom - top (ms) | 0.1-0.5 ms: measured, `s = 1` | 0.5-2 ms: measured, `s = 1` |
|---|---|---|
| sequence_2_11 left | +0.39 +- 0.18, -0.96 | +0.17 +- 0.21, -0.50 |
| sequence_2_11 right | +0.44 +- 0.09, -0.86 | +0.20 +- 0.11, -0.36 |
| R_12_10cp left | +0.01 +- 0.20, -1.33 | (few pairs) |
| R_12_10cp right | +0.61 +- 0.09, -0.75 | +0.16 +- 0.24, -0.41 |

By angular rate, exposures < 0.1 ms, bottom - top (ms): as measured / with the model taken out:

| | 0-20 deg/s | 20-40 | 40-80 | > 80 |
|---|---|---|---|---|
| sequence_2_11 left | +2.98 / +0.32 +- 0.5 | +2.01 / -0.08 +- 0.3 | +0.68 / -0.89 +- 0.3 | +0.75 / -1.62 +- 0.4 |
| sequence_2_11 right | +2.38 / +0.42 +- 0.3 | +2.12 / -0.25 +- 0.2 | +1.92 / -0.41 +- 0.2 | +1.24 / -0.74 +- 0.2 |
| R_12_10cp right | +2.10 / -0.61 +- 0.3 | +2.57 / -0.17 +- 0.2 | +2.18 / -0.15 +- 0.2 | +1.47 / -0.84 +- 0.3 |

1. **Below 0.1 ms the bands flatten** [measured]: the bottom third is 1.5-2.3 ms later than the top third as
   measured, 0.2-0.6 ms *earlier* with the model taken out, 3.6-4.9 ms later with the control. The model (eps 1/65,
   t0 1 ms) is 10-35 % too strong on these four camera-recordings (measured / model 0.73-0.91), and right at head
   rates below 40 deg/s (residual differences -0.6 .. +0.4 ms, within 1-2 sd).
2. **Above 0.1 ms and above 80 deg/s the centroid over-corrects** [measured]: at 0.1-0.5 ms the photometric points
   show 0-45 % of the model's band difference (corner tracks, `exposure.md` 9.4: 60-90 %), at 0.5-2 ms about a third;
   above 80 deg/s the bottom band is over-corrected by 0.7-1.6 ms.
3. **The smear model removes both** [measured, sequence_2_11; `PLSSMEARP`, README: the feature sits at the maximum of
   the correlation of (true image + smeared ghost) with itself, one parameter, the correlation length l of the
   feature]. Bottom - top (ms) with the model and its smear taken out:

   | | < 0.1 ms | 0.1-0.5 ms | 0.5-2 ms | < 0.1 ms: 0-20 / 20-40 / 40-80 / > 80 deg/s |
   |---|---|---|---|---|
   | right, no smear | -0.21 +- 0.09 | -0.86 +- 0.09 | -0.36 +- 0.11 | +0.42 / -0.25 / -0.41 / -0.74 |
   | right, l = 1 px | **-0.01** | **-0.05** | **+0.03** | +0.41 / -0.13 / -0.14 / +0.61 |
   | right, l = 1.5 px | -0.18 | -0.36 | -0.03 | +0.42 / -0.20 / -0.32 / -0.28 |
   | right, l = 2.5 px | -0.21 | -0.60 | -0.11 | +0.41 / -0.22 / -0.36 / -0.80 |
   | left, no smear | -0.56 +- 0.16 | -0.96 +- 0.18 | -0.50 +- 0.20 | +0.32 / -0.08 / -0.89 / -1.62 |
   | left, l = 1 px | -0.23 | +0.20 | +0.19 | +0.22 / -0.16 / -0.65 / -0.31 |
   | left, l = 1.5 px | -0.29 | -0.17 | +0.16 | +0.37 / -0.14 / -0.85 / -0.44 |
   | a cap of the shift at 0.6 px instead (right) | +0.93 | -0.45 | -0.28 | (does not fit) |

   With l = 1 to 1.5 px every exposure class is flat within 0.05-0.4 ms on both cameras. [reading] This is the
   patch size of the photometric points (5 x 5): when the ghost is weaker than the true image (above 0.1 ms) a
   smear of a pixel or two is enough for the patch to stay with the true image; below 0.1 ms the ghost outweighs
   the true image several times and the patch follows it until the smear reaches several pixels. For the corner
   tracks (21 x 21 window) no such measurement was made here (too few of them per band in the observation logs);
   `exposure.md` has them at 60-90 % of the centroid in every exposure class, i.e. a longer l; 5 px is assumed in
   the runs below (flagged: assumed, not measured).

### 3.2 In the estimator: the row time left in the residuals

`PLSLOG` (one record per observation the newest frame ends with) and `out/jobs/pl_bands.py` [measured; outputs
`pl_bands_<seq>.out`]: an observation seen tau late and modelled as d late leaves the residual -(tau - d) x (image
velocity); per group tau - d = -sum(r.v) / sum(v.v), only for points that have rows, not in their host frame. The
estimator absorbs part of a row time (the points and poses adapt), so the size is not the physical one; the sign
and the comparison between the runs are the test. Bottom - top third (ms), exposures below 0.1 ms:

| | `PLS=0` | `PLS=1` | `PLS=-1` |
|---|---|---|---|
| sequence_2_11 corner tracks, left / right | +0.69 +- 0.07 / +0.72 +- 0.07 | +0.07 +- 0.03 / -0.01 +- 0.03 | +0.67 / +0.67 |
| sequence_2_11 photometric, left / right | +0.82 +- 0.05 / +1.02 +- 0.09 | -0.11 +- 0.03 / -0.18 +- 0.02 | +1.18 / +1.88 |
| R_12_10cp corner tracks, left / right | +0.82 +- 0.06 / +0.74 +- 0.04 | -0.01 +- 0.02 / -0.05 +- 0.03 | +0.94 / +0.94 |
| R_12_10cp photometric, left / right | +0.70 +- 0.05 / +1.03 +- 0.05 | -0.14 +- 0.03 / -0.11 +- 0.02 | +1.11 / +1.73 |

Both kinds of observation, both cameras, both recordings: flat with the model (the row, the exposure of each
camera and the sign are applied as intended), larger with the control. Above 0.1 ms the residuals say what 3.1
says: with `PLS=1` the photometric points are over-corrected (bottom - top -0.46 / -0.49 ms at 0.1-0.5 ms, -0.29 /
-0.30 ms at 0.5-2 ms on sequence_2_11, from +0.28 / +0.14 and +0.10 / +0.01), the corner tracks less (-0.10 / -0.21).

### 3.3 The estimator's own bookkeeping [measured, final log lines of the full-length runs]

| | `PLS=0` | `PLS=1` | `PLS=-1` |
|---|---|---|---|
| sequence_2_11: observations gated (%) / photometric points lost per frame | 11.49 / 61.0 | 10.87 / 59.1 | 14.20 / 68.8 |
| R_12_10cp | 9.40 / 51.5 | 9.00 / 50.3 | 11.70 / 57.8 |

The model gates fewer observations and loses fewer points, the control clearly more. A parabola through the three
values puts the best scale of D at 0.7-0.85 of the model's, the same as 3.1.

## 4. Prediction from the geometry, and what the runs show

**The mechanism** [reading, worked out before the runs]. A feature at row y is seen D(y) late. Between two frames
it moves by dy rows, so its measured displacement is the true one times (1 + kappa vy), kappa = dD/dy (9.5 us per
row at the shortest exposures: half the row time), vy its speed in rows per second: the image motion along y is
stretched when the features move towards later rows and compressed the other way. For one feature this telescopes
(its total error is D v at its last frame minus D v at its first); it accumulates in an estimator because features
are replaced: new ones appear at the rows the old ones left. In a steady turn it is exactly a focal-length error
along y of relative size kappa f w (0.2 % at 1 rad/s), whose sign follows the turn, so the rotation error has the
same sign for both senses: a heading rate proportional to the squared rate about the axis that moves the image
along y.

**Which rotation moves the image along stored-image y** [measured, `out/jobs/pl_predict.py`, extrinsics of the
tracks file and gravity from the trajectories]: the vertical is the -x axis of both cameras (left (-0.96, +0.10,
-0.26), right (-0.96, -0.18, -0.20) in camera axes, sequence_2_11): the stored images are on their side, **a heading
rotation moves the image along y in both cameras, by -235 px/s per rad/s in both** (counter-clockwise turn: towards
earlier rows). The two cameras do not cancel; the sign is the same on both pairs of glasses. A counter-clockwise turn
is under-read and a clockwise turn over-read: **the predicted heading rate of an uncorrected estimator is negative**
(clockwise), on any recording with short exposures.

**Size for an estimator that follows the images alone** [measured from recorded gyroscope data and exposures, no
estimator run; `pl_predict.py`: a new set of features at every frame pair; `pl_predict2.py`: features that live
until they leave the image or die, mean life 7 frames as the front end reports on sequence_2_11 (445 tracked, 61
lost per frame), rotation fitted frame-to-map]:

| | yaw rate rms (deg/s) | complete turnover | persistent features | features never dying |
|---|---|---|---|---|
| sequence_2_11 | 52 | -3.5 deg/min | **-2.15** | -1.5 |
| R_12_10cp | | | **-2.65** | |
| sequence_2_12 / 3_17 / 3_18 | | | -1.76 / -1.92 / -2.29 | |
| R_11_5cp | | | -3.50 | |
| sequence_1_19 / 1_20 (glasses B, exposures above 0.1 ms) | | | -0.67 / -0.58 | |
| sequence_4_11 (night) | | | -0.06 | |

(centroid model, no smear; 86 % of the sequence_2_11 figure comes from exposures below 0.1 ms and 70 % from yaw rates
above 60 deg/s, which are 18 % of the time: the wearers turn their heads a lot.) Per turn-test clip: -0.6 to -3.9 deg
on the daylight clips of glasses A.

**What the estimator shows** [measured]. Steady rate of the full-length runs, fit `error = rate + k x turn` over 30 s
windows (`out/jobs/pl_rate.py`, a copy of `im_rate.py`), reference configuration:

| | `PLS=0` (= `E2`) | `PLS=1` | `PLS=-1` | k (deg/turn) |
|---|---|---|---|---|
| sequence_2_11 | -0.095 +- 0.084 | **+0.295 +- 0.102** | **-0.529 +- 0.139** | +0.34 / +0.34 / +0.31 |
| R_12_10cp | -0.140 +- 0.057 | **+0.090 +- 0.053** | **-0.375 +- 0.118** | +0.40 / +0.34 / +0.41 |

- **Sign: as predicted.** Taking the row time out moves the rate up (+0.39 and +0.23 deg/min), doubling it moves
  it down by as much (-0.43, -0.24): linear in the scale, and the uncorrected effect is a negative rate. The turn
  term k does not move: the row time is not a per-signed-turn error.
- **Time pattern: as predicted.** The heading difference between the runs with and without the model, over 30 s
  windows, follows the image-only prediction with correlation +0.51 (sequence_2_11, 39 windows) and +0.28 (R_12, 33),
  and most of it accrues at yaw rates above 60 deg/s as predicted (`out/jobs/pl_transfer.py`,
  `pl_transfer_<seq>.out`; figure `pls/pls_fig2_heading.png`). On the turn test the change of the 16 daylight clips
  of glasses A follows the per-clip prediction with correlation +0.36 (reference configuration).
- **Size: 5 to 10 times smaller than the image-only prediction.** Measured / predicted: 0.17 and 0.10 on the slopes
  of the two full-length runs, 0.125 +- 0.019 and 0.075 +- 0.016 over their 30 s windows, 0.150 +- 0.023 over the
  turn-test clips (reference configuration). By yaw rate (sequence_2_11): 0.28 at 60-120 deg/s,
  0.10 above 120 deg/s. [reading] The estimator does not follow the images alone: the gyroscope holds the rotation
  over the second that a fast head motion lasts, and a row time that the pose cannot explain leaves residuals of a
  pixel and more at the top and bottom rows, where the Huber loss and the gate (1 px) take the observations out
  (section 3.3: the gate removes 2.7 points more with the control). I did not measure these two parts separately;
  the factor 0.1-0.2 is an observation, not a derived number. The heading study's "the images carry 0.6-0.75 of
  the heading change in daylight" was measured for a focal-length error, which does not grow with the head rate.
- **So the hypothesis holds in sign and mechanism, and the model's whole effect is of the size of the observed
  steady rate**: the centroid model accounts for -0.39 deg/min on sequence_2_11 and -0.23 on R_12_10cp, against
  observed rates of -0.10 and -0.14 there (with the calibration states the sunlit recordings turn at -0.12 to
  -0.17 deg/min, `calibration_thermal.md` 5.3). With the centroid model the
  rate overshoots to +0.30 and +0.09: partly because the centroid is too strong where the effect accrues (above
  80 deg/s and above 0.1 ms, section 3.1), and, I believe, partly because a positive rate of 0.1-0.2 deg/min is
  underneath on every recording (what the night recordings show, +0.13): section 5.2 has the runs with the smear.

## 5. Accuracy

Configurations: **reference** (`srif/run.sh`) and **calibrated** (the recommended configuration of
`calibration_thermal.md`: `CAL=r0t0r1t1i0i1gm CALINT=f`, thermal mean `report/thermal/study/tc_mean`, `CALINP=.5
CALGSC=1e-3 CALNO=3e-4 CALFCPL=.07 CALFCPLRW=2e-4 CALHOLD=2 CALHOLDBG=5e-4 CALMEANHOLD=1 CALOPEN=60`; in the turn
test its running-filter form `tmhowc`, without the last two hold switches). Model variants: **centroid** (`PLS=1`),
**smear** (`PLS=1 PLSSMEARP=1.2 PLSSMEAR=5`: correlation length 1.2 px for the photometric points, measured in
3.1; 5 px for the corner tracks, assumed), **control** (`PLS=-1`). Binary v6 (`PLSINT=1`) unless said. All runs
single-threaded with the images from the `.vrs`.

### 5.1 Turn test (`tools/turntest.sh`: same clips, tracks and warm starts; runs through `out/jobs/pl_runq.sh`)

Mean |heading-change error| (deg) over the 28 clips and by group (`out/jobs/pl_tt.py`): **A day** = the 16
daylight clips of glasses A (R_11, R_12, sequence_2_11, 3_18), **A night** = 4 clips of sequence_4_11, **B** = 8 clips
of sequence_1_19 / 1_20; in brackets the mean signed error. Baselines are the stored runs of the earlier studies
(my binary with the switches off reproduces them, section 2) with their rounding samples.

| configuration, model | all 28 | A day (16) | A night (4) | B (8) | clips lost |
|---|---|---|---|---|---|
| reference, off (stored `ref`; rounding samples 0.504, 0.502) | 0.506 | 0.582 [-0.53] | 0.616 | 0.300 | 0 |
| reference, centroid, first order (v3, `PLa1`) | 0.464 | 0.389 [-0.22] | 0.623 | 0.535 | 1 (sequence_1_20 clip 2) |
| reference, centroid (`PLi1`) | 0.398 | 0.390 [-0.22] | 0.624 | 0.300 | 0 |
| reference, smear (`PLs1`) | 0.423 | 0.378 [-0.28] | 0.842 | 0.301 | 1 (sequence_4_11 clip 3) |

Clip-by-clip scatter between two rounding samples of one configuration:
0.02-0.03 deg rms, 0.005-0.012 on the mean of 28, 0.016 on the mean of the 4 night clips.

1. **Daylight, glasses A: the model removes a third of the error in the reference configuration and more than half
   in the calibrated one** [measured]: 0.582 -> 0.39 (centroid) and 0.38 (smear). Every one of the 16 clips moves
   in the predicted direction with the centroid model in the reference configuration (mean change +0.31 deg, rms
   0.36; rounding 0.02). In the calibrated configuration (`PLc*` runs) the mean signed error of these clips goes
   from negative to positive with the centroid (over-corrected, as section 3 says it must be) and to about zero
   with the smear. These are the "steps at fast head motions that no calibration variant changes" of the heading
   study (R_12, sequence_2_11): the row time is what made them.
2. **Night and glasses B: unchanged, as it must be** [measured]: glasses B 0.300 -> 0.300 / 0.301 (centroid /
   smear), night 0.616 -> 0.624 with the centroid (the smear variant loses a night clip, item 3); in the calibrated
   configuration night and glasses B move by at most twice the rounding scatter. [reading] The model is not exactly
   zero there: at 14 ms the bottom rows still get 0.1 ms.
3. **Two clips were lost, both in the reference configuration** [measured]. sequence_4_11 clip 3 with the smear
   variant: the night clip that the heading study lists as lost by 1 ms time shifts; the model's shifts on it are
   0.008 px in the mean and 0.06 px at most, so this is the clip's fragility (its reference run already has 11 %
   error per 5 s). sequence_1_20 clip 2 with the first-order binary v3, in both rounding samples; not lost by any
   v5 / v6 run (section 6). No clip is lost in the calibrated configuration. The rounding sample of the smear variant in the
   reference configuration loses sequence_4_11 clip 3 again, and a first-order run of binary v6 does not lose
   sequence_1_20 clip 2 (3.5 % error per 5 s against 1.0-1.5 %): the first is a robust loss of a fragile clip that I
   could not explain from shifts of hundredths of a pixel; the second I cannot attribute.
4. **Sign-flipped control** [measured]: in the calibrated configuration it loses 2 of the 16 daylight clips and
   more than doubles the error of the other 14, with a mean signed error in the direction predicted; night and
   glasses B do not move.
5. **The two kinds of observation separately** [measured, calibrated configuration]: with the model on the
   photometric observations alone the daylight clips of glasses A are as good as with both kinds; on the corner
   tracks alone they stay where they are without the model. The photometric points (85 % of the observations)
   carry the effect, as the steady-rate study found on stored observations; the assumed smear length of the corner
   tracks does not matter for these judges.
6. **eps and t0** [measured, calibrated configuration]: the whole sweep (eps 1/50, 1/65, 1/100; t0 0.5, 1, 2 ms)
   stays within about twice the rounding scatter of the default, on the 28 clips and on the daylight clips of
   glasses A; the slight order (larger eps and shorter t0 better) is not significant. [reading] Expected:
   where the ghost outweighs the true image D tends to (t_e + w) / 2 and no longer depends on eps, and t0 moves
   all rows together, which the heading does not see (the steady-rate study: a uniform shift does not move the
   rate, the slope along the rows does).

### 5.2 The steady heading rate

**The steady-rate test** (`tools/ratetest.sh` of the steady-rate study: 43 one-minute clips without net rotation;
strata S = sunlit glasses A below 0.1 ms, L = the same recordings in the shade, D = R_12_10cp, N = night, B =
glasses B; heading-change error per minute, deg/min; paired differences clip by clip). The model with smear, in
the estimator, images in the loop [measured, `out/jobs/pl_ratetest_PLs.out`]:

| | S (20) | L (3) | D (4) | N (8) | B (8) |
|---|---|---|---|---|---|
| reference configuration, off (`ref`) | -0.109 +- 0.097 | +0.041 | -0.138 | +0.120 | +0.107 |
| reference, smear (`PLs`) | +0.220 +- 0.071 | +0.106 | +0.043 | +0.123 | +0.128 |
| paired difference | **+0.328 +- 0.070** | +0.065 +- 0.014 | +0.181 +- 0.064 | **+0.002 +- 0.011** | +0.021 +- 0.011 |

No clip ran away (43 of 43). With the thermal law pinned the paired differences are the same within their errors.
**This model in the estimator against the offline removal of the steady-rate study** (the row delay taken out of
stored observations, same clips, same baselines): strength 0.65 of the centroid moved S by +0.33, strength 1.0 by
+0.47 (S), +0.42 (D), +0.11 (B), +0.01 (N). The smear model, whose only fitted number is the photometric correlation
length taken from the row bands of section 3.1 (not from any heading result), moves S by +0.33: **it lands at the
offline study's 0.65**, with night unchanged and glasses B at +0.02 (the offline 1.0 gave +0.11, 0.65 gave
+0.07). In units of the centroid model's effect on the full-length rate the smear model is 0.72 (sequence_2_11:
+0.28 of +0.39 deg/min) and 0.59 (R_12_10cp: +0.14 of +0.23): it lands above the strength that the steady-rate
study's full-length runs prefer for the heading. I did not fit a strength to the heading; as a fitted parameter
next to the physical one, a `PLS` below 1 on top of the smear would lower it [reading, not run].

**Full-length runs**, reference configuration, fit `error = rate + k x turn` over 30 s windows against the batch
result (`pl_rate.py`) [measured, one sample each]:

| rate (deg/min), k (deg/turn) | reference, off (`E2`) | reference, smear (`PLqs`) |
|---|---|---|
| sequence_2_11 | -0.095 +- 0.084, +0.34 | +0.186 +- 0.095, +0.35 |
| R_12_10cp | -0.140 +- 0.057, +0.40 | -0.004 +- 0.047, +0.37 |

(sequence_2_11 and R_12_10cp with the centroid model, first order, reference: +0.295 and +0.090; control: -0.529
and -0.375, section 4.)
Night and glasses B, reference configuration, off -> smear (section 5.3): sequence_4_11 (night) +0.17 -> +0.19
deg/min, sequence_1_19 +0.05 -> +0.07, sequence_1_20 +0.09 -> +0.11, R_11_5cp -0.02 -> +0.08: night unchanged,
glasses B +0.02, as in the rate test.

1. **The negative rate of the sunlit recordings of glasses A is the row time** [measured]: with the model the
   rate moves by +0.28 (sequence_2_11) and +0.14 deg/min (R_12_10cp) in the reference configuration (standard error
   of one rate 0.05-0.1), likewise on the other sunlit recordings and in the calibrated configuration; the turn term
   does not move, and **the difference between the short-exposure and the other minutes of a recording shrinks to
   a third (reference configuration) and to zero (calibrated)**: the exposure split goes without being reversed. In the rate test the sunlit stratum moves by
   +0.33, night by 0.00.
2. **What is left is a positive rate** [measured]: +0.19 deg/min on sequence_2_11 in the reference configuration
   (0.00 on R_12), +0.22 in the sunlit stratum of the rate test, next to +0.12 at night and +0.13 on glasses B. It
   is the baseline the steady-rate study reports for every class (+0.17 +- 0.05 in the reference configuration):
   not this model's to remove.

### 5.3 Error per 5 s window, benchmark score and ATE

Reference configuration, off (`E2`) -> smear (`PLqs`), the five sunlit recordings [measured, `out/jobs/pl_table.sh`;
score and ATE of the benchmark's code, `srif/score.sh`; one sample each]: score 45.6 -> 91.4 (sequence_2_11),
43.5 -> 16.3 (2_12), 19.6 -> 40.1 (3_17), 27.3 -> 51.2 (3_18), 58.9 -> 86.3 (R_12): mean 39.0 -> 57.1; benchmark ATE 2.11
-> 0.31, 2.38 -> 7.24, 8.39 -> 3.25, 7.83 -> 2.12, 1.38 -> 0.38 m; error per 5 s 1.34 -> 1.50 % (2_11), 2.26 -> 2.36
(2_12), 1.19 -> 1.08 (R_12). Centroid model, first order (`PLr1`): 2_11 59.0, R_12 70.5; control (`PLrm`): 19.6, 34.9.

Reference configuration, night and glasses B, off -> smear: sequence_4_11 score 51.4 -> 47.7 (rate +0.17 -> +0.19),
sequence_1_19 80.9 -> 75.8 (+0.05 -> +0.07), sequence_1_20 85.7 -> 80.9 (+0.09 -> +0.11), R_11_5cp 98.0 -> 99.0 (-0.02 ->
+0.08); error per 5 s unchanged (2.07 -> 2.11, 0.90 -> 0.87, 0.94 -> 0.94, 1.15 -> 1.08 %). [reading] On glasses B the
rate moves by +0.02 deg/min in both configurations and the score falls by a few points: small, of one sign, and in
the direction of the positive rate that is already there; at these exposures (0.1-2 ms) the photometric points of
R_12's left camera showed no row dependence at all (section 3.1), so the model may still be slightly too strong
above 0.1 ms.

The calibrated configuration (`TCtmjwcb` against the model with smear, `PLks`; also R_01 .. R_07) was run the same
way (`out/jobs/pl_table.sh`, `pl_rate.py`).

1. **Local accuracy gains where the exposures are short** [measured]: in the calibrated configuration the error per
   5 s falls on all five sunlit sequences of glasses A and on R_06 and R_07, and does not move indoors, at night or
   on glasses B; so does the mean of R_01 .. R_07. One sample per recording: the single values are not each outside
   their own scatter, the common direction on seven sunlit recordings is. In the reference configuration it moves
   both ways (above).
2. **The score and the ATE go both ways** [measured]: in the reference configuration large gains on sequence_2_11,
   R_12, 3_17 and 3_18 and a large loss on 2_12 (above); in the calibrated configuration likewise both ways, with a
   small gain in the mean. [reading] The row time made a negative heading rate that partly cancelled the positive
   rate every recording has (section 5.2); with it gone, the sunlit recordings turn at the positive rate of the
   others, which helps where the old sum was large (3_17, 3_18) and costs where it happened to cancel (2_12). The
   score is not a judge of this model until the positive rate is dealt with; it was not tuned on.
3. **One recording is lost** [measured]: sequence_4_10 (night) runs away in its first 20 s with the model in the
   calibrated configuration, in every variant tried on its first 600 frames (smear, its rounding sample, front end
   off, rotation only, rotation only for the first 10 / 30 s), although the model's shifts there are 0.007 px in the
   mean and 0.06 px at most; it runs with `PLS=0.1`, is degraded by `PLS=1e-6`, and runs with the start alignment
   of the start-up study on top (`VIA=10 VIAT=5 VIAFIT=5`, two samples). This start is the fragile one of the
   start-up and thermal studies (zero start velocity). **I did not find why a change of hundredths of a pixel tips
   it every time** (flagged); the model should not be used without the start alignment. With the alignment the
   recording runs full length (`PLkv`).

## 6. Integration of the inertial samples against the constant-rate approximation

The pose at `stamp + d` comes from the inertial samples integrated around the stamp (`PLSINT=1`, default; `rs.rs`,
section 7): 6 ms before and 20 ms after the stamp, 26 samples of the 1 kHz IMU; inside a sample period the sample is
held (rate and specific force constant, rotation = exponential of rate x time from the last sample boundary), which
is exact for the signal the preintegration itself assumes. The first-order variant is kept (`PLSINT=0`: rate from a
line through the samples within 5 ms, with its slope; `PLSALPHA=0`: the rate at the stamp alone, the literal
constant-rate assumption).

**In pixels** [measured, `PLSCMP=1`: every new observation's shift computed in all the ways; the two turn-test clips
with the fastest head motions and the shortest exposures, and a glasses-B clip]:

| clip | shift, integrated: rms / largest (px) | minus first order with the slope | minus constant rate | ghost mean minus displacement at the centroid time |
|---|---|---|---|---|
| sequence_2_11 clip 4 (314 605 observations) | 1.00 / 8.5 | 0.0037 / 0.10 | 0.017 / 0.23 | 0.0090 / 0.10 |
| R_12_10cp clip 2 (319 955) | 0.44 / 6.7 | 0.0015 / 0.021 | 0.0066 / 0.094 | 0.0045 / 0.059 |
| sequence_1_20 clip 2 (347 822; glasses B) | 0.098 / 2.3 | 0.0004 / 0.009 | 0.0005 / 0.014 | 0.0017 / 0.028 |

Against an observation noise of 0.3 px: the constant-rate assumption is wrong by 0.02 px rms and 0.23 px in the
worst observation of the worst clip; with the slope of the rate by 0.004 px rms and 0.10 px at worst. The ghost's
mean displacement over its own interval (up to 10 ms, `PLSINT=2`) differs from the displacement at the centroid
time by 0.009 px rms, 0.10 px at worst.

**On the turn test** [measured]: centroid model, integrated (`PLi1`, `PLci1`, binary v6) against first order
(`PLa1`, `PLc1`, binary v3): daylight clips of glasses A 0.390 against 0.389 deg (reference configuration), the same
in the calibrated configuration; clip by clip the two differ by 0.016-0.021 deg rms, which is the scatter between two
rounding samples of one configuration (0.02). **One line: for shifts of at most 4 ms the integration changes
nothing measurable in accuracy; it is the default because it costs nothing (3 us per frame), is exact where the
first order is an approximation, and is what a rolling-shutter camera and the ghost's interval need.**
One caveat on robustness: one glasses-B clip (sequence_1_20 clip 2) was lost by the first-order binary v3 in the
reference configuration in both rounding samples (it ran away after frame 300: 55 % error per 5 s), and runs
normally with the integrated binaries v5 and v6. The shifts of the two ways differ by 0.009 px at most on that
clip, so I cannot attribute the loss to the first order itself; v3 also differs from v6 in the translation part
of the shift (`PLSRHO`: v3 takes the depth of every triangulated point, and shifts of 7-26 px were seen from
points whose depth was wrong). A
first-order run of v6 on that clip (`PLSINT=0`) is not lost but is worse than the integrated one (3.5 % against
1.5 %), on one sample: not resolved.

## 7. Relation to VI-BA's RollingShutterData

Read (nothing written or run there): `~/VIBA/visual_inertial_bundle_adjustment/lib/motion/preintegration/
RollingShutterData.{h,cpp}`, `MotionIntegral.{h,cpp}`, `PreIntegration.cpp` (`enumIntegrationSteps`,
`forEachIntegratedMeasurement`), `viba/problem/VisualFactor.cpp` (`RollingShutterVisualFactor`),
`viba/single_session/InitCalibration.cpp` (`initRollingShutterData`, `updateRollingShutterData`),
`interfaces/ark/main_AriaKit_ViBa.cpp` (the pre-step callback). The port is `srif/core_pls/src/rs.rs` (`RsTab`).

**What VI-BA does** [reading of the code]. Per frame: the IMU measurements are integrated with the current IMU
model from (mid - half) to mid and from mid to (mid + half), the rotation / velocity / position increments kept at
every gyroscope sample boundary and re-expressed relative to the mid point; per interval an equivalent constant
rate and acceleration (plus a velocity correction for the position). `getEstimate(dt, v_world_mid, T_world_mid)`
finds the interval, integrates the remaining time, adds `v dt + g dt^2 / 2`, and returns the pose of the body at
dt relative to the mid body, with the rate and velocity there. The visual factor takes dt from the pixel row
(`readout x (row / height - 0.5) - time offset`), evaluates the reprojection at that pose and chains the Jacobians:
pose (adjoint of the relative motion, plus the lever of `v dt + g dt^2 / 2`), velocity (`-dt R`), time offset and
readout time (numeric derivative of the pose by dt). The table is recomputed before every optimizer step with the
updated IMU calibration and biases, which therefore have no Jacobian in the visual factor. Half length: 2 ms +
half of (readout + 1 ms, plus twice the time offset + 1 ms).

**What was taken**: the integration backwards and forwards from the frame's time with the current biases and IMU
matrices; the table at the sample boundaries relative to the stamp; evaluation at any offset inside by integrating
the sample of that interval for the remaining time (so: **inside a sample period the rate and specific force are
constant, the rotation is the exponential of rate x time from the last boundary**, exact for the piecewise-constant
signal the preintegration itself assumes and continuous across boundaries); gravity and the frame's velocity added
at evaluation; recomputation whenever the estimates change (here: for every frame of the window before every
solve and slide) instead of bias Jacobians.

**What differs**: (1) the model enters as a shift of the measurement with the frame's own pose Jacobian, where
VI-BA evaluates the factor at the moved pose and keeps a velocity column; the terms dropped here and their sizes
are in the README ("Jacobian terms": the velocity column is `d rho` x the position column, 0.02 px for a velocity
error of 0.02 m/s at 1 m and 3 ms; relative change of the pose columns `w d` below 1e-2; biases through the
recomputation as in VI-BA) [reading: sizes worked out, not measured by adding the columns]; (2) the interval is 6 ms
before and 20 ms after the stamp (the ghost's own interval reaches t_e / 2 + 10 ms; a plain row time needs only a
few ms) and the end sample is held outside it, where VI-BA throws; (3) the intervals are the packets of the
tracks file (one clock for both sensors); with the time-offset states `td`, `ta` the table is not cut again; (4)
the table also holds cumulative integrals of the rotation and the displacement for means over an interval
(`RsTab::mean`), which give the ghost's mean displacement (`PLSINT=2`); (5) the per-observation time is a function
of row, exposure and camera (`Pls::obs_time`) instead of row alone; `PLSRS` switches it to a plain rolling shutter
(never run on a recording).

**What a rolling-shutter camera (the RGB stream) would need** is listed in the README; the motion table, the
per-row prediction of the front end (`FrSh::nav`, `rel`) and the refresh are the same machinery.

**Not understood in VI-BA's code** (flagged, not guessed): why the interval gets a slack of 1 ms per camera and
another 2 ms; what the slope `SignalStatistics::rate` of an integration step is used for in the compensation.

## 8. Calibration states, a patch-level model, what remains unexplained

**Should eps and t0 become calibration states?** [reading] Not now.
- What an observation tells about them: the Jacobian of the shift is (image velocity) x dD/d(eps, t0). Where the
  ghost dominates (t_e << eps w: the bottom rows below 0.05 ms) D tends to (t_e + w) / 2 and does not depend on eps
  at all; eps is seen only in the transition t_e ~ eps w (exposures of 0.03-0.3 ms, the upper rows), and there the
  smear length of the features enters with the same strength (section 3.1: above 0.1 ms the photometric points show
  a third of the centroid). t0 adds the same time to every row: for short exposures it is a camera time offset
  that switches off with the exposure, so it is separable from a true time offset only through exposure changes.
- So an online estimate needs: a recording that spans exposures from 0.02 to 2 ms with head rotation in each
  class (the sunlit recordings do), the smear model in place with its own parameter per kind of feature (or the
  estimate would absorb it into eps), two states per camera with priors of about 30 % (eps 1/65, t0 1 ms) and the
  columns `zdot dD/d(eps, t0)` next to the intrinsics columns (local columns of the points, as `Gz`); and a check that
  they do not absorb other errors proportional to row x rate. The offline routes are cheaper and already agree:
  the brightness test of `exposure.md` 9.4 (eps 1/50-1/71, t0 0.6-2 ms from 4 to 31 image pairs) and the band
  offsets of section 3.1, which can be run on any stored observation log in ten minutes and put the scale of D at
  0.73-0.91 of the model's.
- The parameter that matters more than eps and t0 is the smear length per kind of feature; it was measured for the
  photometric points only.

**What a patch-level (blur) model would add** [reading]. The front end would predict the target patch as
(t_e I + eps integral of I along the ghost's path) / (t_e + eps w) from the host image and align that, instead of
aligning the plain template and correcting the position afterwards. It would (1) remove the dependence on where on
the ghost a given feature locks (the smear length, the bistable cases between the true image and the ghost), (2)
keep points alive in fast turns in sunlight, where the correlation test loses them (141 000 losses by correlation
on sequence_2_11; a photometric point lives 0.7 s there against 2.9 s on R_01), (3) give each observation its own
uncertainty. It needs the host image around the patch along the path (up to 10-25 px: larger templates or the
host image kept), the motion over the ghost's interval (the table of `rs.rs` has it), and the host template's own
ghost, which is the hard part: both images are blurred by their own motion, and relating one to the other without
the sharp image is a deconvolution unless the host was taken while the head was slow. Not built.

**What remains unexplained or undetermined** (see also section 1):
- The factor 0.1-0.2 between the image-only prediction and what the estimator shows (section 4): observed, with a
  plausible reading, not derived.
- The smear length of the corner tracks (5 px assumed).
- Why the left cameras' bottom third behaves differently at 40-80 deg/s (sequence_2_11: over-corrected by 0.9 ms
  where the right camera is flat; it holds few points).
- The positive steady rate that is left (night, glasses B, and the sunlit recordings once the row time is out):
  not this study's subject (Earth rotation study, steady-rate study).
- The Jacobian terms dropped (velocity column) were sized, not tested by adding them.
- `PLSINT=2` with smear (the mode of the correlation along the ghost's path), `PHRELIN=1` with the model, the `cuda`
  build, `PLSRS` on a recording: not run.

## 9. Switches, code, files

**Switches** (environment of `srif_pls`; all off / neutral by default; full table in the README):
`PLS=s` (1 model, -1 control), `PLSEPS`, `PLSEPS1`, `PLST0`, `PLST01`, `PLSROW`, `PLSTD` (uniform time on top, ms),
`PLSINT` (1 integrated samples, 0 first order, 2 ghost mean), `PLSALPHA`, `PLSHALFB`, `PLSHALF`, `PLSSMEAR` /
`PLSSMEARP` (smear: correlation length of corner-track / photometric features, px), `PLSCAP` / `PLSCAPP`, `PLSRHO`
(1: translation part of the shift only for mature points), `PLSW` (noise inflation), `PLSFE` (front end),
`PLSRS` (plain rolling shutter), `PLSLOG` / `PLSLOGN`, `PLSCMP` (diagnostics).

**Code, by file** (`srif/core_pls/src`, against `srif/core`):
- `rs.rs` (new): `RsTab` (`build`, `eval`, `pose`, `mean`): the body's motion around a frame's stamp from the inertial
  samples; unit tests.
- `pls.rs` (new): `Pls` (parameters, exposures and samples per frame, statistics), `PlsE` (per observation: pixel,
  ray, projection Jacobian, current shift, weight as given), `FrSh` (the front end's view: `nav`, `rel`), `rates`,
  `smear_att`, `setup`, `Pls::obs_time` / `d_model`, `Win::pls_new`, `pls_eval`, `pls_tab`, `pls_disp`,
  `pls_ghost_mean`, `pls_ghost`, `pls_flow`, `pls_rho`, `pls_entry`, `pls_frsh`, `pls_d_px`, `pls_remeasured`,
  `Brk::pls_refresh`, `pls_log_frame`, `pls_done`; unit tests.
- `points.rs`: `Ob::pi` (index of the observation's entry), `Fr::pls`, `Win::pls`. `lib.rs`: the two modules.
- `optimize.rs`: `solve` starts with `pls_refresh`; `add_frame` calls `pls_new` after `intr_new`.
- `slide.rs`: `slide` starts with `pls_refresh`; `ingest_ob`: the observation shifted by a new Gz keeps the shift.
- `calx.rs`: `z0` returns the measured observation (the observation log stays in measured pixels); `intr_refresh`
  keeps the shift applied.
- `main.rs`: `pls::setup` after `photo_setup`, `pls_log_frame` after `photo_after`, `pls_done`.
- `photo/track.rs`: `View::sh`, `sh_nav`, `sh_speed`; `obs` (prediction at the row time); `stereo_init` (curve and
  point at infinity between the two row times); host pose of new points; `realign`. `photo/mod.rs`: `PPt::dh`, the
  host pose refreshed after the first solve.
- `io.rs`, `sim.rs`, `linearize.rs` (a test), `photo/fe_gpu.rs`: the new field of `Ob`.
The record of the second change (integration) is `out/jobs/pl_patch_int.py`.

**Files**: binaries `out/jobs/pl_bin/{v0,v1,v2,srif_pls_v3..v6}`; wrapper `out/jobs/pl_wrap.sh` (`PLBIN`, `PLCAL=1`
recommended calibrated configuration, `PLCAL=2` its running-filter form of the turn test); queue `pl_runq.sh`,
`pl_mkq.py`, `pl_plan1.txt`, `pl_qhi.txt`, `pl_qlo.txt`, `pl_q.log`; checks `pl_bit.sh`, `pl_same.sh`;
analysis `pl_tdband.py` (caches `out/jobs/pl_td/`), `pl_bands.py`, `pl_predict.py`, `pl_predict2.py`,
`pl_transfer.py`, `pl_rate.py`, `pl_tt.py`, `pl_figs.py`; outputs `pl_*.out`; runs `out/srif/<seq>_PL{r0,r1,rm}`
(first-order model, `v2`), `PLq1` (centroid, integrated), `PLqs` / `PLks` (smear, reference / calibrated), turn
test `out/srif/<seq>_YWPL<tag>_c<id>` with tables `out/jobs/yw_tt_PL<tag>.json`; diagnostic logs
`out/srif/<seq>_PLr*.plslog` (0.7 GB, regenerable: delete when the report is accepted).
