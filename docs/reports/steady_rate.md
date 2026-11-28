# The steady heading rate: what it follows, a test for it, and what a row skew of the images does

2026-11-24. Estimator: `build/srif_u2` (frozen copy `out/jobs/sr_bin/srif_u2`; with the switches off identical to
`build/srif_u1`, checked on one clip), reference configuration of `srif/run.sh`; calibrated configurations of
`calibration_thermal.md`. No estimator or tracker source was changed and nothing was built: every experiment uses
existing switches or changes the *observations* offline. Scripts `out/jobs/sr_*`, test `tools/ratetest.sh`, runs
`out/srif/*_SR*`, clip tracks `data/lamaria/<seq>sr<id>*`, figures `report/rate/`, status `out/jobs/sr_status.txt`.

Every statement is marked **[measured]** (a number computed here; the script or log is named) or **[reading]** (my
interpretation). Heading errors are "estimate minus reference", positive counter-clockwise seen from above, in deg
per minute. Reference for all rates: the pseudo ground truth (`pgt_imu.txt`) unless said otherwise; "best" = batch
result. Recording classes: **A sun** = sequence_2_11, 2_12, 3_17,
3_18; **A day** = R_11, R_12, R_13 (glasses A, daylight, controlled set); **A night** = sequence_4_10, 4_11; **B** =
sequence_1_19, 1_20. "Short exposure" = exposure of the left camera below 0.1 ms. Standard errors: least squares;
a block bootstrap (blocks of four consecutive windows, within recordings) gives the same within 20 % unless both
are quoted.

Two sibling studies run in parallel and are not repeated here: the Earth's rotation (`er_*`, `earth_rotation.md`)
and the parasitic-light row-time model inside the estimator (`pl_*`, `parasitic_light.md`). What is here on the row
skew is an independent check on fixed observations, not that model.

## 1. Conclusions

1. **The rate is not steady in time. On the sunlit recordings of glasses A it belongs to the minutes with short
   exposure, and the rest of the time those recordings turn the other way, like the night ones.** [measured,
   `sr_step1.log` C] All windows of the four recordings, fit
   `error = r_short x (minutes below 0.1 ms) + r_long x (other minutes) + k x turn`: with the plain calibration
   states (`Kfg`, 60 s windows) **r_short = -0.28, r_long = +0.05 deg/min**; the same split at every window length
   with the calibrated configurations of `calibration_thermal.md`, in each of the four recordings, and, less
   cleanly, in the reference configuration (-0.24 / +0.42, its turn term fitted next to it). In the cumulative
   curves sequence_2_11 and 3_17 are flat while the exposure is long and fall once it is short.
2. **Inside the short-exposure time it follows how much the head rotates, not the minutes and not the metres.**
   [measured] With the squared rotation about the cameras' x axis during short exposure in the fit (the quantity a
   row skew rectifies, section 2) the minutes term vanishes at 10 s and 60 s windows (the 30 s windows do not
   decide), the rotation at long exposure contributes nothing of that sign, and the distance walked has the wrong
   sign (the rate is *most* negative while the wearer stands and looks around). The coefficient is 0.13 ms with the
   plain states and 0.15 ms in the reference configuration (60 s windows), 8-10 % of what the naive row-skew
   prediction gives at full strength. Whether it grows with the rate or with its square cannot be told.
3. **Everything else turns slowly counter-clockwise**: in the reference configuration night +0.12 +- 0.05 deg/min
   (and there the rate is made while the wearer stands and falls with the walking speed), glasses B +0.06 +- 0.05,
   R_13 +0.04 +- 0.05; the long-exposure minutes of the sunlit recordings +0.05 with the plain states; R_12 is the
   exception (-0.18 +- 0.07, not concentrated in its short-exposure minutes). [measured, `sr_step1.log` A, F]
4. **The geometry gives a row skew the sign of the sunlit rate.** [measured + derivation, section 2] In both SLAM
   cameras the stored image's x axis points down and its y axis (the readout axis) is horizontal, pointing to the
   wearer's left: a rotation about the vertical moves the image along the readout axis, with the same sign in both
   cameras. Rows read later are seen later, so a point that moves along +y is seen to move faster and one that
   moves along -y slower: both senses of a head rotation leave an apparent rotation about the camera's +x axis,
   i.e. a **clockwise (negative) heading error proportional to the integral of the squared rate**, in daylight on A,
   weak on B (longer exposures), absent at night. Sign checked on the data (image velocity along y = +1.05 x focal
   length x rate about the camera x axis).
5. **A row skew of the measured size makes a heading rate of the measured size, and taking out the skew that
   was measured elsewhere makes the classes equal.** [measured, section 5; observations of the reference clip runs
   changed offline, estimator unchanged] (Adding and removing are the same linear operation with opposite signs: the
   removal does not by itself prove that the data hold the skew. The evidence is that the size taken from an
   independent measurement, the row-band time offsets of `exposure.md`, is the size that closes the gap.)
   - Adding a pure row skew of 6.4 us per row (what `exposure.md` 9.4 measured below 0.1 ms; zero at the image
     centre, so no mean time shift) to the observations changes the rate by **-0.54 +- 0.09 (S), -0.41 +- 0.10
     (R_12), -0.39 +- 0.05 (B), -0.21 +- 0.03 (night)** deg/min; negative in 40 of 43 clips. The estimator passes
     12 +- 1 % of the naive prediction (points that live through a head turn anchor it; only the turnover of
     points passes), which is the 8-10 % of conclusion 2 for a skew somewhat smaller than the 5.2 us per row
     measured in the bands of `exposure.md`.
   - Removing the parasitic-light model's row-dependent delay (each frame's own exposure) at full strength changes
     the rate by **+0.47 +- 0.07 on S** (positive in 20 of 20 clips), +0.42 on R_12, +0.11 +- 0.04 on B, +0.01 at
     night, +0.02 on the long-exposure clips: it acts where the rate is and nowhere else. At 0.65 of the model
     (the ratio of the band offsets measured in `exposure.md` 9.4 to the model's, fixed before the removal runs) the change is
     **+0.33 +- 0.05: S goes from -0.10 +- 0.10 to +0.23 +- 0.09, and the five strata agree at +0.17 +- 0.05
     deg/min** (chi2 1.0 on 4 degrees of freedom). With the thermal law pinned the change is the same, and there
     the strata, which differed significantly before the removal, agree after it.
   - Controls on the same observations (section 5.3): a *uniform* delay of 1 ms on the short-exposure frames does
     not move the mean (+0.02 +- 0.04; the slope along the rows is what is rectified); photometric points alone
     keep the rate, corner tracks alone lose it (S +0.27 +- 0.11, to the level the removal gives); the left camera
     alone triples it on the sunlit clips (-0.61 +- 0.11) and not on B; a gyro bias walk four times tighter or
     looser changes no class (within 0.02); row bands (top or bottom third only) cannot tell, and are not expected to.
6. **Reading: two parts.** [reading] `rate = baseline + row-skew term`. The baseline is about +0.1 to +0.2
   deg/min everywhere (night +0.12, long-exposure minutes +0.05, every class +0.17 +- 0.05 once the row delay is
   removed, B included: its own small skew term is about -0.07): its cause is not determined here (the Earth's rotation is
   the sibling study's subject; the yaw study's switch moved our rate by 0.00 to -0.03 only). The row-skew term is
   about -0.33 deg/min of short-exposure time on the sunlit recordings of A (plain states), about -0.07 to -0.1 on
   B, zero at night. This accounts for the pattern A sun negative / A night positive / B near zero with one unknown
   instead of three. R_12 does not fit cleanly (section 3.4) and night has structure of its own (the rate sits in
   the standing phases).
7. **The test** (`tools/ratetest.sh`, section 4): 43 clips of 71 s without net rotation on nine recordings, 4-6
   minutes on stored observations, 9-18 with images. It reproduces the full-length runs (correlation 0.98 for
   the reference configuration) and resolves a *change* of 0.03 deg/min on the sunlit class (rounding sample:
   0.008). **It does not resolve 0.05 deg/min as an absolute rate** (standard error 0.10 on the sunlit class, 0.13
   at night, reference configuration): windows of 60 s scatter by about 0.4 deg, more than the yaw study assumed.
   Use it with paired differences.
8. **Expected gain: large, but only together with the baseline.** [measured, sections 5.2 and 6.3] Full-length
   runs on the stored observations of three sunlit recordings (sequence_2_11, 2_12, 3_17; thermal law pinned), row
   delay removed at 0.65 of the model: the split by exposure is gone and each recording turns at the same positive
   rate; the benchmark score rises on two of the three and falls on 2_12, where the two parts had cancelled. With
   the remaining constant also taken out (what-if on those runs) all three gain clearly. A cruder what-if on the
   stored calibrated runs of all eleven recordings raises the mean score as well.
9. **Recommended next step.** (a) The per-observation row time is worth un-parking (the sibling study implements
   it): its row-dependent part alone, applied to the observations with each frame's exposure, removes the
   difference between short- and long-exposure minutes on full-length runs. What this work adds for it: only the
   slope of the delay along the rows matters for the heading; the strength the heading wants is less than the
   model of `exposure.md` (0.65 over-corrects slightly on full-length runs, 1.0 clearly), so the strength should be
   fitted or be a state; judge it on the paired S stratum of `ratetest.sh` and on r_short = r_long of full-length
   runs. (b) The baseline (positive, the same in every class once the row term is gone) is then the whole remaining
   rate and decides the score together with it: without it the row-time model changes single recordings by much
   in either direction and the mean hardly. It does not respond to the gyro bias walk; whether it is the Earth's
   rotation is the other sibling study's question, and the rate test with the row delay removed is a clean place to
   measure it.

## 2. Which rotation moves the image along the readout axis, and what a row skew predicts

**Geometry** [measured, `sr_geom.py`: factory extrinsics `T_b_s` of `aria_calibration.json`, mean specific force
of `raw/imu0`]. Camera axes in the body frame (imu-right) and their components along "up":

| | x_c (image columns) | y_c (image rows = readout axis) | z_c (optical axis) |
|---|---|---|---|
| left camera (cam0) | (0.98, 0.07, -0.19), x_c . up = -0.86 .. -0.96 | (0.20, -0.25, 0.95), y_c . up = +0.05 .. +0.28 | (0.02, -0.97, -0.25) |
| right camera (cam1) | (0.99, 0.03, -0.15), x_c . up = -0.86 .. -0.96 | (0.03, -1.00, 0.00), y_c . up = -0.23 .. -0.31 | (-0.15, -0.01, -0.99) |

(both pairs of glasses alike; the ranges are over the first ten minutes of four recordings; over whole recordings
the mean of x_c . up is -0.67 to -0.80: the head is down for much of the time.) In both cameras the x axis of the stored image points down (it is the body x axis within 9-11 deg) and
the y axis is horizontal, pointing to the wearer's left (y = z x x with z forward and x down): the stored images
are the scene turned by a quarter turn, and **the readout runs from the right edge of the scene (y = 0, read
first) to its left edge (y = 479, read 9 ms later)**. A far point on the optical axis moves at
`f w (-u_c.y, +u_c.x)` px/s for a body rotation at rate w about the unit axis u (u_c = the axis in camera
coordinates): along +y for a positive rotation about the camera's own x axis. So the rotation that moves the image
along the readout axis is the rotation about body x, i.e. **about the vertical when the head is level: the heading
itself**, in both cameras with the same sign: a turn to the left (counter-clockwise from above, positive heading
rate) is a negative rotation about x_c and moves the image along -y. Checked on the observations of a clip
(`sr_obsmod.py`, section 5): the y velocity of the points near the image centre is +1.05 (left) and +1.09 (right)
times f times the gyroscope's rate about x_c.

**Prediction.** Let the content of row y be seen D(y) = D0 + s y later than the stamp (s > 0: `exposure.md` 9;
below 0.1 ms the bottom third is 2 ms behind the top third over 318 rows: s = 6.4 us per row measured, 8.4 in the
model at 0.04 ms). A point whose true image position is y(t) is observed at y_obs with y_obs = y(t + D(y_obs)),
so its observed velocity is `v / (1 - s v)`, about `v (1 + s v)`: faster when it moves along +y (with the
readout), slower against it. In a rotation about x_c at rate w the image velocity is f w, so the images report the
rate `w (1 + s f w)`: the error `s f w^2` has the same sign for both senses of rotation. It is an apparent
rotation about +x_c, whose component along the vertical is `s f w_cx^2 (x_c . up)`, negative with the head level:

    heading rate error = s f w_cx^2 (x_c . up)  <  0        (s f = 1.5 ms per rad/s at 6.4 us/row, f = 241.5 px)

With the recorded rates (mean of w_cx^2 0.6-1.0 rad^2/s^2 on every recording: the wearers turn a lot, 5-7 full
turns of absolute rotation per minute; x_c . up = -0.7 to -0.8) this is **-3 to -4 deg/min at full strength**
[measured, `sr_feat.log`], fifteen times the observed rate. [reading] The estimator does not see it at full
strength, and should not: a point that is tracked from before a head turn to after it is observed at rest at both
ends, where the skew shifts nothing, so the turn it spans is measured without error. Only what is carried by
points that are created and lost while the head moves passes into the heading: rotations longer than the life of
the points. The share that passes is a property of the estimator and the motion; section 5 measures it (12 %).
The same derivation holds for any image motion along y (rotation about the optical axis for points off the centre
columns, translation past near points): the apparent rotation is `(s / f) x mean(v_y^2)` about +x_c.

What this predicts, to be compared with the measurements [reading]:
- sign: clockwise (negative), whatever the sense of the turns: fits A sun;
- where: at short exposure only (the skew falls from 8 us/row at 0.04 ms to 4 at 0.3 ms, 1.5 at 1 ms, 0.3 at
  14 ms in the model): daylight on A, weak on B (never below 0.2 ms), nothing at night: fits, but leaves the
  positive rates unexplained;
- what it follows: the squared rotation about x_c while the exposure is short, not time: section 3.2;
- **row bands**: the stretch `1 + s v` is the same in every band when D is linear in the row (the model's D is
  nearly linear: 0.65 / 1.9 / 3.3 ms at the centres of the thirds), so a mask of the top, middle or bottom third
  does *not* change the rate much; the offset D0, which is what differs between bands, is not rectified. (The task
  statement expected the rate to grow from top to bottom; that would hold for an error proportional to D, not to
  its slope.)
- a **uniform time shift** of the short-exposure frames is likewise not rectified: it should move single clips
  (rate x shift at the ends) and not the mean.

## 3. Step 1: the rate described from what is on disk

Nothing was run for this section. `sr_feat.py` makes a 0.1 s table per recording (rates about body and camera
axes from the 1 kHz gyroscope, their squares and products, exposure, gain, temperatures, the vertical in the body,
speed and bias of the stored run `E2`); `sr_win.py` cuts every recording into consecutive windows of 10, 30 and
60 s with the heading-change error of each stored run (clip metric of the yaw study, 3 s ends; 2 s for the 10 s
windows) and the drivers summed over the window; `sr_joint.py` / `sr_reg.py` fit them; `sr_step1.sh` reruns every
regression quoted here into `sr_step1.log`. Runs: `E2` (reference configuration), `Kfg` (plain states), and the
calibrated configurations of `calibration_thermal.md` (`TCtmjwcb`: states around the thermal mean; `TCff`: thermal
feed-forward).

### 3.1 The rate per recording

`error = rate x T + k x turn` over all 30 s windows, reference configuration (`E2`), against the pseudo ground
truth [measured, `sr_step1.log` A]:

| recording | class | rate, k |
|---|---|---|
| sequence_2_11 | A sun | -0.09 +- 0.10, +0.21 |
| sequence_2_12 | A sun | -0.02 +- 0.07, +0.37 |
| sequence_3_17 | A sun | +0.07 +- 0.10, +0.44 |
| sequence_3_18 | A sun | -0.00 +- 0.11, +0.53 |
| **A sun** | | -0.02 +- 0.05, +0.41 |
| R_11_5cp | A day | -0.09 +- 0.09, +0.12 |
| R_12_10cp | A day | -0.18 +- 0.07, +0.13 |
| R_13_15cp | A day | +0.04 +- 0.05, +0.14 |
| sequence_4_10 | A night | +0.16 +- 0.07, +0.20 |
| sequence_4_11 | A night | +0.06 +- 0.08, +0.24 |
| **A night** | | +0.12 +- 0.05, +0.22 |
| sequence_1_19 | B | +0.08 +- 0.07, -0.11 |
| sequence_1_20 | B | +0.04 +- 0.06, -0.09 |
| **B** | | +0.06 +- 0.05, -0.10 |

- [measured] **The reference.** The pseudo ground truth is the one tied to surveyed points, so its rates are the
  ones to keep; per window it is noisier (0.09 deg) than the batch result, which costs nothing in a mean.
- With the calibration states the sunlit recordings turn clockwise over the whole recording
  (`calibration_thermal.md` 5.3); in the reference configuration the turn term absorbs part of the rate.

### 3.2 A sun: short exposure, and rotation while the exposure is short

[measured, `sr_step1.log` C, D; coefficients of the squared-rotation terms in ms: error = c x PX with PX =
integral of w_cx^2 (x_c . up) dt of the left camera, negative; the full-strength prediction of section 2 is c =
+1.56 ms] 60 s windows, minutes short / other: plain states -0.28 / +0.05, reference configuration -0.24 / +0.42
(10 s: -0.17 / +0.33; its turn term is fitted next to it); squared rotation at short exposure: +0.13 (plain states),
+0.15 ms (reference configuration).

- [measured] The split by exposure is there at all three window lengths, in all four configurations and in each
  of the four recordings. **"Steady in time" is the wrong description**; "per minute of bright light" is the
  simplest right one.
- [measured] Between "per minute of short exposure" and "per unit of squared rotation at short exposure" the 10 s
  and the 60 s windows choose the rotation (the minutes term vanishes, the rotation term is several standard
  errors), the 30 s windows do not decide. Rotation at long exposure does nothing. The coefficient is 8-10 % of
  full strength for the measured skew.
- [measured] Per metre: no. With minutes and distance together the distance term is positive: the rate is most
  negative while the wearer stands and smaller in walking. The tag visits (39-44 % of the time: bending over a
  tag, walking around it) are where the head rotates most.
- [measured] By size of the rate (classes 0.5-1, 1-2, above 2 rad/s of the rotation about x_c at short exposure)
  the coefficients are not consistent between window lengths: **whether the effect grows as the rate or as its
  square, and whether it fades at the highest rates (a smeared ghost), cannot be determined from these data.**
- [measured] Not significant next to the exposure split (`sr_step1.log` G, H; `sr_obsdrv.py` on the stored
  observation logs of 2_11, 2_12, 3_17): IMU and camera temperature and their rates of change, head-down share,
  gait intensity, observations per frame, share of corner tracks, left/right asymmetry of the points (the right
  camera holds 12 % more), mean row of the points (28 rows above the centre), bottom minus top third. Not available
  on disk: the depth of the points (far / sky share); the stored logs hold pixels only.
- [measured] The gyro bias estimate along the vertical changes between head-down and head-level windows because
  the bias vector is fixed in the body and the vertical is not; its change over a window correlates with the
  heading error. A constant rotation between the body frames of estimate and reference would do this (heading
  error = c . change of the vertical in the body), but fitted directly that term is small and changes no
  coefficient above. Not followed further.

### 3.3 Night, glasses B

- **Night** [measured, `sr_step1.log` F; windows later than 150 s, so that the first minutes do not decide]:
  positive at all three window lengths and in both recordings (+0.12 +- 0.05 in the reference configuration over
  the whole recordings, 3.1). It is not uniform either: with the squared walking speed in the fit the rate is
  largest at rest and falls with the speed, in both recordings alone and in the reference configuration.
  Equivalent descriptions (the tag visits make them collinear): a rate per minute of head-down time, or the
  squared rotation about the cameras' y axis. Temperature change: nothing. sequence_4_10 also gains a large heading
  error in its first minutes, in the reference configuration as well: the start, not the rate.
  [reading] At night the positive rate is made while the wearer stands at a tag and looks around, the opposite of
  the sunlit recordings, where standing is where the rate is most negative. I did not find what does it; a row
  skew cannot (0.3 us/row at 14 ms; the removal experiment of section 5 changes night by +0.01).
- **Glasses B** [measured]: +0.06 +- 0.05 in the reference configuration, small against the batch result as well
  (which is three times less noisy on B: 0.078 deg per window). Against the batch result the same speed pattern as
  in the sun, smaller: negative at rest, rising with the speed.
- **A day (R_11, R_12, R_13)** [measured]: see 3.1 and 3.4.

### 3.4 What does not fit

- [measured] **R_12_10cp** has the short exposures (51 % of its frames below 0.1 ms, median 0.076 ms as in
  sequence_2_11 and 3_17) and the measured row dependence (`exposure.md` 9.4), and its rate is negative (-0.18 +-
  0.07 in the reference configuration), but not in the short-exposure minutes: the split by exposure and the
  squared rotation at short exposure are near zero there, against clearly positive coefficients on the sunlit
  recordings. In the experiments its clips respond to an added or removed skew like the others (section 5).
  [reading] One recording of 17 minutes; I cannot tell a fluctuation from a real difference (it is colder, 28 C
  against 40 C at the cameras, and worn by another person on another day).
- [measured] **A rate that is zero mean but tied to the head attitude is in every class** (the speed^2 terms of
  3.2 and 3.3: negative at rest and positive in walking on A sun and on B, the reverse at night). These are large
  against the means they average to.
- [not determined] **Roll and pitch.** Gravity holds them, so no steady tilt rate can show; the tilt part of the
  heading-change metric is 0.14-0.35 deg per 60 s window in every stratum (`sr_tt_rp.json`) with no difference I
  could attach to the exposure. A row skew also makes an apparent rotation about the horizontal part of x_c (0.6
  of the heading part when the head is 37 deg down), which the accelerometer would absorb into the tilt or its
  bias; with a tilt time constant of seconds that is 0.01-0.02 deg and not measurable here.

## 4. The rate test

`tools/ratetest.sh <tag> [ENV=val ...]` (its head is the manual). Machinery of the turn test, with its own copies
so that nothing of the turn test is touched: `out/jobs/sr_run.sh` (the settings of `srif/run.sh`, plus `OBS=` for
a run on stored observations and the `.vrs` rule), `sr_warm.py` (warm start from `E2`, table `sr_init.txt`),
`sr_clipref.py` (reference side, `sr_clipref.json`), `sr_tt.py` (table). Images come from the `.vrs` recordings
(`VRS=1` in every run here; tracker `out/jobs/sr_bin/srif-track-vrs`).

**Clips** [`sr_select.py`, `sr_clips.txt`, frozen]: 60 s windows on a 10 s grid, at least 70 s after the start of
the recording, with pseudo ground truth in both end windows and a net rotation about the vertical of at most 0.25
turn (mean |turn| of the chosen ones 0.13); per recording and stratum the wanted number is taken evenly over the
recording (nearest candidate to equally spaced times: the choice never looks at our error). Tracks start 10 s
before the window and end 1 s after it (71 s, 710 frames).

| stratum | clips | recordings | |
|---|---|---|---|
| S | 20 | sequence_2_11 (3), 2_12 (6), 3_17 (5), 3_18 (6) | share of frames below 0.1 ms at least 0.8 |
| L | 3 | sequence_2_11, 2_12, 3_17 | the same recordings, share at most 0.2 (few such windows are without net rotation) |
| D | 4 | R_12_10cp | any exposure (0.4-0.6 short) |
| N | 8 | sequence_4_10, 4_11 | night |
| B | 8 | sequence_1_19, 1_20 | glasses B |

The windows are representative of their strata [measured, `sr_select.log`]: for S the selected windows have 5.6
turns of absolute rotation per minute, PX -40 rad^2/s and 1.21 m/s against 5.7, -39 and 1.20 for all windows of
the stratum, and the stored runs give the same rate on them as on all windows of the stratum within the
standard error.

**Metric.** Heading-change error across the window against the pseudo ground truth (`--ref best` for the batch
result), the 10 Hz estimate interpolated to the reference instants inside the first and the last
3 s; per stratum the mean (deg per 60 s = deg/min) with its standard error from the scatter of the clips, the same
from a joint fit with `k x turn` per pair of glasses, and, with `CMP=<tag>`, the **paired differences** clip by clip.

**Results** [measured, `out/jobs/sr_tt_<tag>.txt`]:

| run | S (20) | L (3) | D (4) | N (8) | B (8) |
|---|---|---|---|---|---|
| `ref`: reference configuration, images | -0.109 +- 0.097 | +0.041 +- 0.141 | -0.138 +- 0.206 | +0.120 +- 0.130 | +0.107 +- 0.122 |
| full-length `E2` on the same windows | -0.080 +- 0.100 | -0.011 +- 0.094 | -0.094 +- 0.184 | +0.125 +- 0.139 | +0.126 +- 0.130 |

Paired differences (deg/min; mean +- standard error [largest of a clip]):

| | S | L | D | N | B | all clips: rms, largest |
|---|---|---|---|---|---|---|
| `refR` - `ref` (rounding sample `ROWCHUNKS=0`, images) | -0.008 +- 0.010 [0.09] | -0.029 +- 0.027 | -0.035 +- 0.012 | -0.006 +- 0.016 | -0.004 +- 0.008 | 0.040, 0.09 |
| `rp` - `ref` (replay of the stored observations) | +0.008 +- 0.005 [0.05] | +0.001 | +0.001 | +0.000 +- 0.005 | -0.001 | 0.017, 0.05 |

- [measured] **Repeatability.** A rounding sample moves a clip by 0.04 deg rms (0.09 at most) and a stratum mean by
  0.008 (S, B), 0.006 (N), 0.03-0.035 (D, L: few clips). A run on the stored observations is the run with images
  within 0.017 deg rms. **A change of 0.03 deg/min of S and of 0.05 of N or B is outside the rounding scatter.**
  With one thread `ROWCHUNKS=0` changes nothing on stored observations; their rounding sample is one thread against
  two.
- [measured] With another calibration the stored observations of the reference run are not exactly those the
  front end would make: compare a run with images to a run with images (`ffi` for the pinned thermal law) and a
  run on stored observations to one on stored observations (`ff`).
- [measured] **Reproduction of the full-length runs.** Reference configuration: clips against `E2` on the same
  windows: correlation 0.983, rms difference 0.075 deg, mean difference -0.018. With the pinned thermal
  calibration the clips reproduce the full-length runs of that configuration as well, each class within the test's
  error.
- [measured] **It does not resolve 0.05 deg/min as an absolute number.** The clips scatter by 0.43 deg per 60 s
  window (reference configuration, which adds its turn term on windows that are not exactly without rotation),
  not by the 0.2-0.3 the yaw study expected, so 20 clips give 0.10 and 8 clips 0.13. The sunlit rate is not seen
  with the reference configuration (-0.11 +- 0.10). Resolving 0.05 absolutely would take far more sunlit windows:
  with the limit on the net rotation the four recordings hold 61 candidates on the 10 s grid, perhaps 30 that do
  not overlap, so it cannot be reached on these data without relaxing that limit. I kept the size asked for and
  recommend the paired reading instead.
- [measured] **Calibration states that are released inside a clip must not be the calibrated baseline.** With the
  recommended configuration started in every clip (hold, then the prior arriving over a minute: `cal`) the S
  stratum ends far from the same windows of the full-length run, single clips by much. [reading] A freshly
  released focal length or gyro scale can take a rotation-dependent error over 70 s; the same states cannot once
  they have settled. The pinned law (`CALPIN=1`, nothing estimated) is the calibrated configuration of the test.
- [measured] Time: tracks once 642 s (two at a time, loaded machine); reference configuration with images 530 s
  (`JOBS=2 THR=2`, machine at load 15), 750-1090 s at load 25-30; on stored observations 250-380 s (`JOBS=4 THR=1`).

How to run it on a change:

    tools/ratetest.sh x VRS=1 CMP=ref BIN=/path/to/srif SWITCH=val               # images, reference configuration
    tools/ratetest.sh x VRS=1 CMP=ffi $(cat out/jobs/sr_ff.env) BIN=... SWITCH=val   # images, thermal law pinned
    tools/ratetest.sh x OBSFROM=ref JOBS=4 THR=1 CMP=rp SWITCH=val              # stored observations (estimator-side changes)
    tools/ratetest.sh x OBSFROM=ref JOBS=4 THR=1 CMP=ff $(cat out/jobs/sr_ff.env) SWITCH=val
    python3 -I out/jobs/sr_tt.py x --cmp ff [--ref best]                         # the table again

## 5. Experiments

All on the fixed observations of the reference clip runs (`ratetest.sh ref KEEPOBS=1`), replayed with the
reference configuration unless said (`out/jobs/sr_exp.sh <name> "<operations>" [switches]`); paired differences
to the replay of the unchanged observations (`rp`). The observations are changed by `out/jobs/sr_obsmod.py`:
row and camera masks, and `skew:<model>:<gain>`, which moves every observation by `gain x D(row) x v`, v being
the image velocity of that observation: rotation part from the gyroscope at the frame time through the camera
model, translation part from the point's own observations in the neighbouring frames after removing the rotation
(central differences; checked against plain differences of the tracks: correlation 0.96 / 0.99 in x / y, slope
1.07 / 1.02). `gain > 0` adds a delay D to what the estimator sees, `gain < 0` takes one out. This uses the frames
before and after each observation and the stored pixels: it is an offline diagnostic, **not** the parasitic-light
model in the estimator.

### 5.1 A row skew added, and the parasitic-light row delay removed

Paired differences to the unchanged observations (deg/min; mean +- standard error over the clips) [measured,
`sr_tt_<name>.txt`; figures `rate/exp_skew.png`; the others `rate/exp_other.png`]:

| experiment (name) | S (20) | L (3) | D (4) | N (8) | B (8) |
|---|---|---|---|---|---|
| row skew **added**: D = 6.4 us x (row - 240), every frame (`inj`: `skew:lin6.4:1`) | **-0.535 +- 0.088** | -0.094 +- 0.133 | -0.414 +- 0.102 | -0.210 +- 0.034 | -0.385 +- 0.047 |
| the same skew with the other sign (`injm`: `skew:lin6.4:-1`) | +0.381 +- 0.052 | +0.098 +- 0.101 | +0.409 +- 0.085 | +0.246 +- 0.051 | +0.389 +- 0.048 |
| parasitic-light row delay **removed**, model x 1.0, own exposure of each frame, without its value at the image centre (`rmp`: `skew:pls:-1`) | **+0.469 +- 0.071** | +0.019 +- 0.056 | +0.417 +- 0.133 | +0.009 +- 0.003 | +0.105 +- 0.037 |
| the same x 0.65 (`rm65`) | **+0.327 +- 0.050** | +0.012 +- 0.038 | +0.283 +- 0.096 | +0.005 +- 0.002 | +0.068 +- 0.024 |

The factor 0.65 was fixed before the result of any removal run was seen (after the injection run): it is the ratio of the measured band offsets of
`exposure.md` 9.4 to the model's (bottom minus top third: 1.65 ms measured in the mean of four camera-recordings
against 2.67 ms below 0.1 ms; 0.94 against 1.27 at 0.1-0.5 ms; 0.42 against 0.62 at 0.5-2 ms).

Absolute rates of the strata before and after (deg/min, against the pseudo ground truth):

| | S | L | D | N | B | weighted mean, chi2 of "all strata equal" (4 d.o.f.) |
|---|---|---|---|---|---|---|
| reference configuration (`rp`) | -0.101 +- 0.096 | +0.042 +- 0.140 | -0.137 +- 0.207 | +0.121 +- 0.130 | +0.106 +- 0.122 | +0.01 +- 0.06, 3.2 |
| row delay x 0.65 removed (`rm65`) | +0.226 +- 0.089 | +0.054 +- 0.172 | +0.146 +- 0.154 | +0.125 +- 0.129 | +0.174 +- 0.115 | **+0.17 +- 0.05**, 1.0 |

- [measured] **Sign.** An added skew of the sign the sensor has makes the heading rate more negative in 40 of the
  43 clips (18 of 20 S, all D, N and B); removing the model's delay makes it more positive in all 20 S clips, all
  D and all B clips, and does nothing at night (largest change of a night clip 0.03 deg) or on the long-exposure
  clips of the sunlit recordings (-0.06 to +0.13). The geometry of section 2 is confirmed by the estimator itself.
- [measured] **Linear.** The skew of the other sign moves the rate the other way by as much: +0.41 / -0.41 (D),
  +0.25 / -0.21 (N), +0.39 / -0.39 (B); on S +0.38 +- 0.05 against -0.54 +- 0.09 (the difference of the two sizes,
  0.15 +- 0.10, is not significant).
- [measured] **Size.** 6.4 us/row moves S by -0.54 +- 0.09 deg/min. The full-strength prediction for the same clips
  (`s f PX`, section 2) is -3.5 deg/min, so the estimator passes **0.145 +- 0.022 of it on S, 0.12 on R_12, 0.11
  on B, 0.064 +- 0.013 at night; 0.122 +- 0.013 over all clips** (`sr_resp.py inj`). Clip by clip the response
  follows the clip's squared rotation only loosely (correlation 0.4): the share depends on how long the points
  live through each motion. The split of section 3 fits, through this response, a skew somewhat smaller than the
  5.2 us/row measured in the bands (mean of four) and the 8.4 of the model at 0.04 ms, within the errors.
- [measured] **Removal.** At the strength fixed beforehand the S stratum moves by +0.33 +- 0.05 (reference
  configuration; the same with the thermal law pinned): about the whole difference between the short-exposure
  minutes and the rest (section 3). R_12's clips move like the sunlit ones (+0.28 +- 0.10). Glasses B move by
  +0.07 +- 0.02: the model gives their 1.5-1.8 ms exposures a skew of 1-1.5 us/row.
- [measured] **After the removal the classes agree.** In the reference configuration, whose turn term already
  hides part of the differences (chi2 3.2 before), the five strata are at +0.23, +0.05, +0.15, +0.13, +0.17 after
  the removal (chi2 1.0), weighted mean **+0.17 +- 0.05 deg/min**. With the thermal law pinned the strata differ
  significantly before the removal and agree after it, at a positive rate of the same size. [reading] What is
  left is one positive rate of the size of the Earth's vertical rate at this latitude (+0.185). I did not test
  what it is; the earlier `EARTHRATE` test (rate changed by 0.00 to -0.03, `imu_integration.md` 8.1) says it is
  not simply the Earth's rate in the gyroscope, and that test is worth repeating on this test now that the skew
  term can be taken out (the sibling study's subject).

- [reading] **What these experiments can and cannot show.** They measure the estimator's response to a row
  delay (sign, size, where it acts) on real motion and real tracks. The removal is the addition with the other
  sign, so it would move the rate up by the same amount whether or not the images hold the delay; that they do
  hold it is `exposure.md`'s measurement (row-band time offsets, brightness offsets). The link made here is
  quantitative: the independently measured delay, put through the measured response, gives the measured
  difference between short- and long-exposure minutes (0.33 +- 0.05 against the split of section 3), and removes
  the difference between the classes.

### 5.2 Full-length runs on stored observations

The stored observation logs of the reference runs of sequence_2_11, 2_12 and 3_17 (`EX0` = `E2`, trajectories
identical), replayed over the whole recording with the thermal law pinned (`sr_full.sh ff`), and the same with the
row delay removed at 0.65 of the model (`sr_full.sh ffrm65`). All windows of the three recordings, against the
pseudo ground truth [measured, `SRWIN=_F sr_joint.py`, `sr_win_F_{30,60}.json`]:

- [measured] **Over whole recordings the removal does what it does on the clips**: the short-exposure minutes go
  from a negative to a positive rate, the other minutes stay, and the split by exposure is gone.
- [measured] **What is left is one positive rate, about the same on each of the three recordings.**
- [measured] **0.65 of the model is slightly too much for the heading**: the squared-rotation term changes sign
  (several standard errors each side). Its zero, and the zero of the split, lie below 0.65 of the model: **the
  heading wants less of the model than the band offsets of the corner tracks measured.** [reading] Either the
  delay is not linear in the image velocity at the rates that matter (a smeared ghost) or the photometric points
  feel less of it than the corner tracks; not separated.
- [measured] **Score.** With the row delay removed two of the three recordings gain and sequence_2_12 loses,
  because its uncorrected run had the smallest rate of the three and now turns at the common positive rate like the
  others. With that remaining constant taken out afterwards (what-if) all three gain clearly, more than the best
  single constant taken out of the uncorrected runs gives. [reading] The row term is worth its points only
  together with the baseline.

### 5.3 Other experiments on the fixed observations

Paired differences to the unchanged observations (`rp`), deg/min [measured, `sr_tt_<name>.txt`]; in brackets the
largest change of a clip:

| experiment (name; switches / operation) | S (20) | L (3) | D (4) | N (8) | B (8) | all clips: rms |
|---|---|---|---|---|---|---|
| uniform image delay of +1 ms on the frames below 0.1 ms (`cse1`: `skew:constse1:1`) | +0.022 +- 0.043 [0.39] | +0.005 | -0.002 +- 0.095 | 0 | 0 | 0.139 |
| the same, -1 ms (`csem1`) | -0.008 +- 0.023 [0.30] | +0.001 | -0.016 +- 0.042 | 0 | 0 | 0.073 |
| only the observations in rows 0-160 (`b0`) | +0.080 +- 0.068 [0.65] | +0.047 +- 0.152 | +0.151 +- 0.102 | -0.013 +- 0.042 | +0.063 +- 0.050 | 0.242 |
| only the observations in rows 320-480 (`b2`) | -0.002 +- 0.102 [1.34] | +0.057 +- 0.029 | -0.038 +- 0.143 | -0.118 +- 0.116 | -0.141 +- 0.056 | 0.355 |
| rows 320-480 minus rows 0-160 | -0.082 +- 0.098 | +0.010 +- 0.133 | -0.188 +- 0.124 | -0.105 +- 0.086 | -0.204 +- 0.086 | all 43 clips: -0.113 +- 0.052 |
| photometric points only (`k6`: `KINDS=6`) | +0.029 +- 0.008 [0.08] | -0.013 +- 0.013 | +0.026 +- 0.020 | +0.024 +- 0.016 | +0.016 +- 0.009 | 0.042 |
| corner tracks only (`k1`: `KINDS=1`) | **+0.268 +- 0.114** [1.08] | -0.022 +- 0.129 | -0.414 +- 0.389 | +0.122 +- 0.125 | +0.055 +- 0.116 | 0.501 |
| left camera only (`c0`: `ONECAM=1 CAL=r0`) | **-0.512 +- 0.106** [1.74] | -0.077 +- 0.115 | -0.224 +- 0.055 | -0.097 +- 0.067 | +0.136 +- 0.032 | 0.492 |
| gyro bias walk 4.4 times smaller (`bgs`: `BGW=5e-6`) | +0.005 +- 0.012 [0.18] | -0.006 +- 0.014 | +0.004 +- 0.007 | +0.007 +- 0.010 | -0.000 +- 0.002 | 0.040 |
| gyro bias walk 4.5 times larger (`bgl`: `BGW=1e-4`) | +0.000 +- 0.019 [0.23] | +0.016 +- 0.019 | -0.016 +- 0.014 | -0.003 +- 0.026 | +0.004 +- 0.005 | 0.067 |

Absolute rates of the same runs: corner tracks only S +0.17 +- 0.14, L +0.02, D -0.55 +- 0.26, N +0.24 +- 0.13, B
+0.16 +- 0.16; left camera only S -0.61 +- 0.11, D -0.36 +- 0.23, N +0.02 +- 0.10, B +0.24 +- 0.12; rows 0-160 S
-0.02 +- 0.09, rows 320-480 S -0.10 +- 0.09. No run ran away.

- [measured] **A uniform time shift is not rectified.** A delay of 1 ms added to every short-exposure frame moves
  single S clips by up to 0.39 deg (0.19 rms) and their mean by +0.02 +- 0.04 (-1 ms: -0.01 +- 0.02; slope of the
  rate against a uniform time error +0.015 +- 0.024 deg/min per ms: none); a row skew whose delays are smaller
  (0.73 ms mean |D|) moves the mean by -0.54 +- 0.09. This is the prediction of section 2, and it is why the
  exposure study's uniform, exposure-dependent image time did not help and why the time-offset state does not
  either: the heading error is made by the *slope* of the delay along the readout axis.
- [measured] **Row bands do not discriminate, as predicted, and the mask is too rough a tool.** Top third against
  bottom third on S: -0.02 +- 0.09 against -0.10 +- 0.09 (paired -0.08 +- 0.10): neither "zero at the top" nor a
  growth to the bottom can be claimed. Dropping two thirds of the observations moves a clip by 0.24-0.36 deg rms,
  ten times the rounding scatter. Over all 43 clips the bottom band is 0.11 +- 0.05 more negative than the top
  band, night included (-0.10 +- 0.09): not specific to short exposure. [reading] The two bands are the left and
  the right part of the scene in both cameras, which differ in more than the readout time (overlap of the two
  cameras, direction of the flow in walking); I do not read this as evidence for or against the skew.
- [measured] **The photometric points carry the rate; the corner tracks do not.** Without the corner tracks
  nothing changes (S +0.03 +- 0.01, clips within 0.09 deg). With the corner tracks alone the sunlit stratum goes
  from -0.10 to +0.17 +- 0.14 (paired +0.27 +- 0.11) and night and B stay positive (+0.24, +0.16): the level the
  removal of the row delay gives (+0.23). [reading] With corner tracks alone the gyroscope sets more of
  the heading (the turn test showed the same) and less of an image-side error passes, as at night, where the
  response to the added skew is half that in daylight. R_12 goes the other way (-0.41 +- 0.39, four clips).
- [measured] **One camera makes the sunlit rate three times larger**: left camera alone S -0.61 +- 0.11 (paired
  -0.51 +- 0.11), R_12 -0.22 +- 0.06, night -0.10 +- 0.07, while glasses B move the other way (+0.14 +- 0.03).
  [reading] Fits an error that is in the images of the short-exposure recordings and is held back by the second
  camera (points followed into the other camera live longer through a turn); it does not fit a gyro-side cause,
  which one camera less would not change by its sign per class. The right camera alone cannot be run with the
  existing switches (`ONECAM` reads camera 0). Not examined further.
- [measured] **Gyro side: the bias walk does nothing**, in any class, over a factor of twenty (4.4 times tighter:
  every stratum within 0.007 +- 0.012, clips within 0.18; 4.5 times looser: within 0.016 +- 0.02, clips within 0.23). [reading] Neither part is a bias that lags: the row term because it
  comes from the images, and the baseline because a world-fixed or slowly varying gyro rate that the bias absorbed
  with some lag would pass more with a tighter walk; it passes the same. For the sibling study: the baseline
  behaves as if the heading took a slow rate about the vertical at a share that the bias walk does not control.
  The second IMU's gyroscope in place of the first, and a bias fixed at the batch value, were not tried (no switch).
- [measured] **Calibration**: pinning the thermal law on these windows without net rotation moves the strata
  against the factory calibration by amounts small against the rate itself (night most, upwards): the calibration
  is not the rate (it is the turn term).
- **Night** [measured]: the same experiments say what night is not: no response to the removal of the model's
  delay (+0.005 to +0.009), half the daylight response to an added skew (-0.21 +- 0.03), nothing from the bias
  walk, nothing from the point kinds within its errors (photometric only +0.02 +- 0.02; corner tracks only +0.12
  +- 0.13); the left camera alone -0.10 +- 0.07. What differs at night (14 ms exposure, gain 15, blur with
  exposure-centre stamps) was not turned into an experiment: there is no switch for it and the stored
  observations cannot be re-made with another exposure.

## 6. Causes, what would remove them, expected gain

### 6.1 Cause per class, with the strength of the evidence

| class | measured rate (deg/min, pseudo ground truth) | cause, as far as the evidence goes | strength |
|---|---|---|---|
| **A sun** (2_11, 2_12, 3_17, 3_18) | negative over the recording with the calibration states: -0.28 in the short-exposure minutes, +0.05 in the others (plain states, 60 s) | (1) a **row skew of the images at short exposure, rectified by the head's rotation about the vertical**: about -0.33 of short-exposure time; (2) the baseline of the other classes | (1) **strong**: place (the exposure split, in each recording), driver (squared rotation at short exposure, several standard errors at two of three window lengths), sign (geometry, and the estimator's response in 40 of 43 clips), size (a skew of the measured size makes the measured rate), and removal (the row delay taken out at the strength measured elsewhere moves the stratum by the whole difference, and only where the exposure is short). That the skew is the parasitic light of the sensor rests on `exposure.md` 9, not on this work: what is shown here is that *an image-time error growing along the readout axis at short exposure* does it. (2) [reading] |
| **A day** (R_11, R_12, R_13) | R_11 -0.09, R_12 -0.18, R_13 +0.04 (reference configuration) | the same two parts in the mean ([reading]: R_12's clips respond to the removal like the sunlit ones, +0.28 +- 0.10, and end at +0.15) | **weak**: within R_12 the rate is not in its short-exposure minutes (section 3.4) |
| **A night** (4_10, 4_11) | +0.12 +- 0.05 (reference configuration); largest at rest, falling with the walking speed | not the row skew (removal: +0.01). The baseline, cause **not determined**: made while the wearer stands at a tag and looks around; not the temperature change; the Earth's rotation is the sibling study's question | what it is *not*: measured. What it is: open |
| **B** (1_19, 1_20) | +0.06 +- 0.05 (reference configuration) | [reading] the baseline minus a small skew term: removal of the model's delay at B's exposures moves its clips by +0.07 +- 0.02 (x 0.65) to +0.11 +- 0.04 (x 1.0) | the removal response is measured; that B's sensors have the model's skew at 1.5 ms is taken from `exposure.md` (one brightness estimate on B) |

[reading] In one line: **our estimator has a positive baseline rate (about +0.1 to +0.2), and on top of it a
clockwise term wherever the exposure is short enough for the image rows to be seen at different times.** The three
classes of the task statement (A sun -, A night +, B 0) are one positive rate and one negative term of different
size, not three effects.

### 6.2 What would remove it

1. **The row-dependent image time per observation** (`exposure.md` 9.5 item 2; the sibling study implements it).
   [measured here] Its row-dependent part alone, applied offline to the observations with each frame's exposure at
   0.65 of the model's strength, takes the sunlit stratum from -0.10 +- 0.10 to +0.23 +- 0.09 and the R_12 clips
   from -0.14 to +0.15 (reference configuration), without touching night. Things this work says about how to build
   and judge it:
   - the *slope* of the delay along the rows is what matters for the heading; the mean delay (a uniform time
     shift) is a different, non-rectified error (section 5.3);
   - the strength should be measured, not taken from the model: at 1.0 the correction overshoots by 0.14 deg/min
     on S, and on full-length runs even 0.65 (the band offsets of the corner tracks) is slightly too much for the
     heading, which wants less (section 5.2); eps (and t0) as states, or a factor fitted on r_short = r_long;
   - judge on the paired S stratum of `ratetest.sh` and on r_short / r_long of full-length runs; a correct model
     makes r_short equal to r_long (and both positive until the baseline is understood);
   - a row mask is not a substitute (5.3), and calibration states released inside a short test hide the effect.
2. **The baseline**: not addressed here. If it is the Earth's rotation it has to be taken out at the place where it
   enters; the yaw study's switch did not do it, and after the row term is gone it is the whole remaining rate of
   every class.
3. Not a remedy: tighter or looser gyro bias walk, more weight on the images, one camera, corner tracks or
   photometric points alone (section 5.3).

### 6.3 Expected gain in the benchmark score

What-if on the stored runs of the recommended calibrated configuration [measured, `sr_whatif.py`,
`sr_whatif.log`; the benchmark's own scoring through `srif/score.sh`]: every step of the estimate is turned back
about the vertical by the heading error a rate model predicts at that time; nothing is estimated again. Models: the
short-exposure term out (a constant rate per minute below 0.1 ms), that and a constant baseline out, the baseline
only, and each recording's own fitted constant rate.

- [measured] With the short-exposure term gone the four sunlit recordings gain clearly in score and ATE, three of
  them by much, sequence_2_12 little (its remaining error is not a constant rate: its own fitted rate does no
  better). On the R recordings the same term lowers the score: there the data did not show it (section 3.4) and a
  constant per class is too crude. The mean of the eleven rises, more if the term is applied to the sunlit
  recordings only.
- [measured] The baseline out as well raises the night recordings and sequence_1_20 and lowers sequence_1_19: a
  constant for everybody is again too crude per recording, and the mean is no better than with each recording's
  own constant.
- [measured, section 5.2] **The what-if above is too optimistic for the row term alone**, because it leaves the
  long-exposure minutes at their positive rate and takes the short-exposure minutes to zero. In the full-length
  runs with the row delay really removed the whole recording turns at the baseline: two of three recordings gain,
  sequence_2_12 loses; with the baseline taken out of those runs as well all three gain.
- [reading] **Expected gain: the row-time model alone brings the sunlit recordings of glasses A to the baseline
  rate (the mean of the three rises a little, single recordings move by much in either direction); the row-time
  model and the baseline together raise those recordings clearly and, by the cruder what-if, night and
  sequence_1_20 as well: a clear gain on the mean of the eleven.** The order matters for the score, not for the
  work: either part alone uncovers the other, as the calibration states uncovered both.

## 7. What I could not determine

- **The baseline** (night, long exposure, what is left everywhere after the row delay is removed): cause not
  determined. It has the size and sign of the Earth's vertical rate; the yaw study's `EARTHRATE` switch did not
  move it. At night it is made in the standing phases (largest at rest), and I found no mechanism for that;
  whether the same structure exists in the long-exposure minutes of the sunlit recordings could not be resolved
  (too few minutes).
- **R_12_10cp**: why its rate is not in its short-exposure minutes although its clips respond to the removal like
  the sunlit ones. One recording; fluctuation or real, I cannot say.
- **The law in the rate**: proportional to the rotation or to its square, and whether the effect fades at high
  rates because the ghost smears. The window regressions do not agree between window lengths (3.2); the
  experiments add or remove a delay that is linear in the image velocity by construction, so they do not test it.
- **Why the estimator passes 12 % of the naive prediction** (6 % at night): my explanation (points that live
  through a head motion anchor it) is a reading; I did not vary the life of the points to test it.
- **Translation.** The same skew acts on the image motion that walking makes (flow to the left in the left
  camera, to the right in the right one: +y and -y). The experiments include it (the velocity of every observation
  is used), but I did not separate its share; the regressions say the rate is larger at rest than in walking, so
  rotation dominates.
- **The photometric front end.** The experiments shift the measured pixels as a pure delay would. Whether the
  alignment of a patch on an image that is a sharp exposure plus a smeared ghost behaves like a pure delay was not
  tested; the size found (less than the model) may hide such effects. The offline removal uses velocities from
  the neighbouring frames (non-causal); an estimator has to predict them from its state.
- **Depth of the points** (far / sky share) as a driver: not on disk (the stored logs hold pixels only).
- **Roll and pitch**: a matching absorbed part cannot be seen in the output (3.4).
- **The interaction with the calibration**: on the S windows (no net rotation) the reference configuration is
  less negative than the calibrated runs. The yaw and thermal studies read this as the turn term cancelling part
  of the rate; that it happens on windows without net rotation means the cancellation is not through the net turn
  (my guess: turns of the two senses differ in head attitude). Not examined.
- **An absolute test at 0.05 deg/min** was not reached (section 4).
- **Literature**: not searched; `exposure.md` 9.6 found no work on parasitic light in visual odometry. The effect
  derived in section 2 is the one an unmodelled rolling shutter has (a readout-axis stretch proportional to the
  image velocity along that axis); I did not look for a reference that states its rectified form.

## 8. Files

Nothing outside these names was changed; no estimator, tracker or reader source was touched, no crate was copied
(`srif/core_rate` was not needed: every experiment is an existing switch or a change of the observations), nothing
was built. Base of all runs: `build/srif_u2` (= `srif/core` of 2026-11-24 15:23), frozen as
`out/jobs/sr_bin/srif_u2`.

- **Test**: `tools/ratetest.sh`; `out/jobs/sr_run.sh` (one run; settings copied from `srif/run.sh`), `sr_clips.txt`
  (43 clips, frozen), `sr_select.py` + `sr_select.log` (how they were chosen), `sr_warm.py` + `sr_init.txt` (warm
  starts from `E2`), `sr_clipref.py` + `sr_clipref.json` (reference side, motion of every clip, the stored
  full-length runs on the same windows), `sr_tt.py` (table), `sr_ff.env` (thermal law pinned: the calibrated
  configuration of the test), `sr_cal.env` (states with opening: not for the test). Frozen binaries
  `out/jobs/sr_bin/` (`srif_u2`, `srif_u1v`, `srif_u1`, `tc_v7`, `srif-track-vrs`).
- **Step 1**: `sr_geom.py` (camera axes), `sr_feat.py` -> `sr_cache/<seq>.npz` (0.1 s driver tables), `sr_win.py`
  -> `sr_win_{10,30,60}.json` (`SRWIN=_F`: the table of the full-length experiment runs), `sr_reg.py`,
  `sr_joint.py` (regressions), `sr_step1.sh` -> `sr_step1.log` (every regression quoted), `sr_obsdrv.py` (drivers
  from the stored observation logs; per-frame statistics `sr_cache/<seq>_obsstat.txt`), `sr_fig1.py`, `sr_fig3.py`.
- **Experiments**: `sr_obsmod.py` (observation logs with masks and added / removed row delays), `sr_exp.sh` (one
  experiment on the clips), `sr_full.sh` (full-length runs on the stored observations of the reference runs),
  `sr_resp.py` (response against each clip's motion), `sr_fig2.py`, `sr_whatif.py` + `sr_whatif.log` (score
  what-if), queues `sr_q1.sh`, `sr_q2.sh`, `sr_q3.sh`.
- **Logs and tables**: `out/jobs/sr_tt_<tag>.txt` / `.json` (one per run of the test), `sr_rt_<tag>.log`,
  `sr_status.txt`.
- **Runs**: `out/srif/<seq>_SR<tag>_c<id>.{txt,log,run}` (clips; `SRref` also `.obs`, 0.6 GB, kept for the sibling
  studies), `out/srif/<seq>_SRF<tag>.*` (full length on stored observations), `out/srif/<seq>_SRW<variant>.*`
  (what-if trajectories and their scores).
- **Tracks**: `data/lamaria/<seq>sr<id>{c0,c1,2,2ns,w2}.txt` (43 clips, made from the `.vrs` recordings).
- **Figures** (`report/rate/`): `exp_skew.png`, `exp_other.png` (experiments).
