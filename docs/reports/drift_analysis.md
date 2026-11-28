# What limits the filter on the long LaMAria recordings (run P60d)

2026-11-23. Analysis only: no estimator was run or changed. Recordings: sequence_2_11, sequence_4_11, R_12_10cp
(the three bad ones) and sequence_1_19 (the good one, other pair of glasses). Scripts `out/jobs/dr_*`, figures
`report/drift/`, logs `out/jobs/dr_*.log`, numbers `out/jobs/dr_cache/*.json`.

Every statement below is marked **[measured]** (a number computed here, with the script that gives it) or
**[reading]** (my interpretation).

## 1. Conclusions

1. **The error is a heading error.** [measured] After the similarity alignment the error is horizontal (vertical part
   0.08-0.17 m rms of 0.45-1.9 m). If the heading of the filter is taken from the pseudo ground truth and nothing else
   is touched, the ATE falls from 1.92 / 1.85 / 1.58 m to 0.54 / 0.51 / 0.27 m (88-97 % of the squared error) and the
   benchmark's score rises from **47.6 / 52.0 / 56.1 to 83.1 / 80.0 / 88.5** (sequence_2_11 / 4_11 / R_12_10cp;
   sequence_1_19: 80.2 to 95.5). With the local scale corrected as well: 93.5 / 90.0 / 92.7 (the batch system has
   95.0 / 93.6 / 82.1). Scale alone gives +0.5 to +4 points, the vertical nothing.
2. **It is 3-5 degrees in 17-20 minutes, and it is made in a few short turns, not everywhere.** [measured] Heading
   error at the end: -5.1, +4.0, -3.7 deg (+1.25 deg on sequence_1_19). 113 %, 74 % and 116 % of it accrue in the 40-44 %
   of the time in which the head turns about the vertical faster than 30 deg/s; while the yaw rate is below that the net change is
   +0.6, +1.1, +0.6 deg. Making the filter error-free in the **ten worst 10 s pieces** (100 s of 1000-1200 s) would
   give ATE 0.37 / 0.41 / 0.24 m and **score 85.5 / 83.7 / 92.8**; ten random pieces give 1.76 / 1.71 / 1.36 m. In most of
   those pieces the wearer turns around (100-400 deg net in 10 s) while leaving or approaching a tag, or circles a tag with
   the head down; the translation error in them is small (a few cm).
3. **The heading error follows the rotation made, with the sign of the device.** [measured] Over 20 s windows the
   heading error increment is proportional to the signed rotation about the vertical: +1.12 +- 0.12, +0.73 +- 0.11,
   +0.86 +- 0.15 e-3 rad/rad on the three recordings of the first pair of glasses (+0.40, +0.26, +0.31 deg per full
   turn; the estimate over-rotates), **-0.43 +- 0.10 e-3 on the other pair** (sequence_1_19). The same against the pseudo
   ground truth instead of the batch result (0.89, 0.68, 0.76, -0.48 e-3). Resolved by body axis, the coefficient of
   the IMU x axis (the axis nearest the vertical when the head is level) is +1.5, +1.3, +1.8 and -1.3 e-3; the batch
   adjuster's own estimate of the gyroscope x scale against the factory calibration is +1.4, +1.5 (4_11, R_12) and
   -1.6 e-3 (1_19). [reading] The filter follows the factory-calibrated gyroscope through fast turns, and the
   factory scale is off by about 0.15 % with opposite signs on the two devices. This is one cause, not the whole
   of it: see 4 and section 7.
4. **The heading error is the same in every filter run, and in the earlier filter.** [measured] Runs P60d, A64p, C50d
   end with the same heading error within 0.1-0.5 deg on each recording; the earlier filter XG1 has the same steps at
   the same times (correlation of the 10 s heading increments with P60d 0.72-0.88). It is therefore not estimator
   noise: it comes from what the runs share (inputs, calibration, model). The run with the batch adjuster's
   gyroscope matrix applied beforehand (O63g) halves it on sequence_4_11 (heading 3.4 -> 1.8 deg, ATE 1.85 -> 1.07 m) and
   changes little on the other three.
5. **The control points see nothing but this global shape.** [measured] Tag error = trajectory error at the time of the
   visit (correlation 1.00, mean difference 0.01-0.07 m). There are no revisits: every tag is seen in one interval of
   15-40 s, except one of sequence_2_11 (two visits 187 s apart, 1.29 m apart in the estimate). Restricting every tag
   to one visit changes the score by 0.0-0.3 points. Revisit inconsistency explains none of the loss.
6. **Short-term accuracy is not the problem.** [measured] Relative error over 10 s against the batch result: median
   0.062-0.077 m (0.6-0.7 % of the path), about what the batch result itself shows against the pseudo ground truth
   (0.076-0.084 m). Observations per frame, exposure and gain in the worst pieces are those of the rest of the
   recording.
7. **SLAM Dunk's causal VIO loses accuracy in the same way, three to four times more** [measured]: heading error -12.9,
   +15.5, -10.7 deg (same signs as the filter), 80-97 % of its squared ATE is heading; in addition its scale wanders
   by 4-6 % rms (filter: 0.7-0.8 %).

What to fix [reading]: the yaw error made during fast turns. Two things are worth separating in the next runs:
the rotation-proportional calibration (gyroscope scale now, camera model next) and how much the visual observations
constrain the heading through a turn-around (which is where tracks are shortest).

## 2. The numbers that matter

Filter P60d against the pseudo ground truth. ATE = rms position error after similarity alignment; score = the
benchmark's code on the constructed trajectory (`tools/lamaria_score.py --fill`). [measured: `dr_shape.py`,
`dr_where.py`, `dr_gyro.py`, `dr_score_all.sh`; table `out/jobs/dr_score/scores_all.txt`]

| ATE m (score) | sequence_2_11 | sequence_4_11 | R_12_10cp | sequence_1_19 |
|---|---|---|---|---|
| as estimated | 1.92 (47.6) | 1.85 (52.0) | 1.58 (56.1) | 0.45 (80.2) |
| heading from the pseudo ground truth | 0.54 (83.1) | 0.51 (80.0) | 0.27 (88.5) | 0.15 (95.5) |
| local scale from it | 1.69 (51.5) | 1.69 (54.2) | 1.57 (56.6) | 0.38 (83.4) |
| vertical from it | 1.92 (47.6) | 1.85 (52.3) | 1.58 (56.1) | 0.44 (80.1) |
| heading + scale | 0.21 (93.5) | 0.25 (90.0) | 0.19 (92.7) | 0.10 (99.3) |
| heading + scale + vertical | 0.17 (93.2) | 0.24 (89.8) | 0.18 (92.6) | 0.07 (99.5) |
| heading from the batch result instead | 0.50 (85.6) | 0.54 (78.7) | 0.21 (80.1) | 0.09 (95.6) |
| 3 / 5 / 10 worst 10 s pieces error-free (score) | 63.1 / 74.5 / 85.5 | 68.3 / 75.2 / 83.7 | 76.7 / 86.9 / 92.8 | 95.5 / 98.9 / 99.6 |
| heading error predicted by a gyroscope scale error removed (*) | 1.31 (63.1) | 0.75 (70.8) | 1.53 (56.6) | 0.37 (85.5) |
| SLAM Dunk batch | 0.17 (95.0) | 0.24 (93.6) | 0.45 (82.1) | 0.18 (94.5) |

How the what-if trajectories are made: on the keyframes of the pseudo ground truth every step of the estimate is
turned about the vertical by the heading error at that time (5 s median of the attitude difference), or rescaled by
the ratio of chord lengths over the surrounding 20 s, or given the reference's vertical component; the corrections are
interpolated to the 10 Hz poses, and for "heading" the attitudes are turned as well. The ATE of the batch-referenced
row is against the batch result. (*) `gd` of `dr_gyro.py`: every step and attitude turned back by the integral of
`k_a` x (rotation about the vertical measured by body axis a), `k` = the batch adjuster's gyroscope scale minus
factory averaged over the *other* recordings of the same pair of glasses (1.41, 1.46, 1.52 e-3 for 2_11): a prediction
of the size of the effect, not a filter result.

Caveats [reading]: the pseudo ground truth was made with the control points, so "heading from the pseudo ground
truth" imports them; that is the point of the test, but 83-88 is an upper bound for a perfect heading with today's
scale. On R_12_10cp the batch result's own heading wanders by about +-0.6 deg against the pseudo ground truth
(`shape_R_12.png`, grey line of the third panel), and the batch heading gives 80.1 where the pseudo ground truth
gives 88.5: there the batch result is the worse reference, and its own score (82.1) is limited by the same thing.

Heading, vertical and scale by themselves (est - reference; [measured] `dr_shape.log`, `dr_where_*.log`,
`dr_turn.log`):

| | sequence_2_11 | sequence_4_11 | R_12_10cp | sequence_1_19 |
|---|---|---|---|---|
| heading error at the end, against batch / pseudo ground truth (deg) | -5.15 / -5.1 | +4.02 / +3.4 | -3.66 / -2.8 | +1.25 / +1.0 |
| rms about its mean (deg) | 1.33 | 1.02 | 0.95 | 0.36 |
| straight-line fit (deg/min), residual (deg) | -0.22, 0.39 | +0.17, 0.39 | -0.18, 0.29 | +0.07, 0.13 |
| per full turn, from 20 s increments (deg / 360 deg) | +0.40 +- 0.04 | +0.26 +- 0.04 | +0.31 +- 0.05 | -0.16 +- 0.04 |
| rotation about the vertical: signed / absolute (turns) | -10.8 / 114 | +5.3 / 106 | -2.0 / 110 | -2.2 / 100 |
| accrued while yaw rate > 30 deg/s (share of time) | -5.80 deg (40 %) | +2.96 deg (41 %) | -4.23 deg (44 %) | +0.24 deg (50 %) |
| accrued during tag visits +-3 s (share of time) | -3.40 deg (41 %) | +2.35 deg (43 %) | -0.52 deg (39 %) | +1.05 deg (44 %) |
| rms increment over 10 / 80 / 640 s (deg) | 0.20 / 0.53 / 2.60 | 0.17 / 0.53 / 2.24 | 0.16 / 0.52 / 2.73 | 0.12 / 0.23 / 1.04 |
| growth exponent of that (0.5 random walk, 1 steady drift) | 0.65 | 0.60 | 0.74 | 0.57 |
| 10 s pieces with a heading step above 0.3 deg | 18 of 119 | 9 of 113 | 5 of 102 | 2 of 92 |
| vertical error, no tilt allowed in the alignment: rms (m), slope (m per 100 m) | 0.33, -0.083 | 0.16, +0.004 | 0.16, +0.045 | 0.17, -0.041 |
| scale of the similarity alignment (reference / estimate) | 1.0096 | 1.0072 | 0.9956 | 0.9935 |
| local scale over 20 s against the batch result: mean, wander rms (%) | -0.42, 0.81 | -0.23, 0.84 | +0.09, 0.66 | +0.45, 0.38 |
| the same against the pseudo ground truth [its floor: batch against it] | 0.82 [0.66] | 1.91 [1.68] | 0.95 [0.88] | 0.64 [0.61] |
| translation error of a 10 s piece, heading removed: median / p90 (m) | 0.07 / 0.21 | 0.04 / 0.17 | 0.06 / 0.16 | 0.03 / 0.12 |
| relative error over 10 s against the batch result: median (m, % of path) | 0.077, 0.66 | 0.062, 0.61 | 0.068, 0.62 | 0.068, 0.56 |

Answer to "steady drift, discrete events or slow wander": [measured] neither a steady rate nor a random walk describes
it well (growth exponent 0.6-0.74; a straight line leaves 0.3-0.4 deg rms of 1.0-1.3). [reading] It is a staircase:
steps of 0.2-0.8 deg at turn-arounds, mostly of one sign per recording because the turns at the tags are mostly made in
one direction and the error has the sign of the turn. The good recording has the same mechanism with a third of the
coefficient and few net turns.

Scale is the second item: after the heading it is worth 4-12 points (heading 80-88, heading + scale 90-93.5).
[measured] The wander against the batch result is 0.7-0.8 % rms over 20 s on the three bad recordings and 0.4 % on
the good one; against the pseudo ground truth it cannot be told from the reference's own noise. I did not analyse where
the scale error is made.

## 3. Method in brief

- References. Pseudo ground truth `pgt_imu.txt` (keyframes, 0.2-1 s): the global reference for every ATE. SLAM Dunk's
  batch result (20 Hz), moved rigidly onto the pseudo ground truth (its own world is tilted by 0.6-5.4 deg against the
  vertical [measured, `dr_explore.py`]): the local reference for increments, because the pseudo ground truth's attitude
  scatters by 0.2-0.4 deg per keyframe. Every local result was repeated against the pseudo ground truth where its noise
  allows (heading curve, turn regression, what-if scores); the two agree except on R_12_10cp (above).
- Heading error: the rotation about the vertical in `R_ref R_est^T` after a gauge alignment (rotation about the
  vertical + translation); a constant rotation between the two body frames is fitted on the horizontal part of the
  attitude difference and removed (0.03-0.05 deg against the pseudo ground truth, 0.2-0.3 deg against the batch
  result, whose IMU frame is its own [measured, `dr_body.py`]). The attitudes of the filter and of the batch result at
  common instants differ by 0.03-0.05 deg rms at high frequency: no time offset between them (fit: 0.0-0.2 ms).
- Where it accrues (`dr_where.py`): the recording is cut into 10 s pieces; "patching" a piece replaces the filter's
  steps in it by the batch result's steps (turned by the heading error the filter arrived with) and turns the rest of
  the trajectory back by the heading error accrued inside; the ATE against the pseudo ground truth of the patched
  trajectory says what the piece costs. Greedy: pieces patched one after the other, each time the best one.
- Control points (`dr_cp.py`): the benchmark's own functions, on the converted estimate of the P60d run.

## 4. sequence_2_11 (score 47.6, ATE 1.92 m)

Figures: `drift/shape_2_11.png` (error, heading, scale against time, tag detections), `drift/map_2_11.png`,
`drift/where_2_11.png` (heading steps, translation error, cost of each piece, motion, observations, exposure, gain),
`drift/img_2_11_*.png` (camera images of the eight worst pieces).

- [measured] Heading error -5.15 deg at the end. Flat for the first 580 s (-0.4 deg), then -4.7 deg in the last 600 s.
  By quarter of the recording: -0.12, -0.29, -2.26, -2.47 deg for -0.5, -4.1, -3.1, -3.2 signed turns, i.e. 0.8, 0.2,
  2.1, 2.2 e-3 rad/rad: the coefficient is not constant in time (`dr_halves.py`).
- [measured] Tag visits (41 % of the time) hold -3.40 deg of it. With all tag visits error-free the ATE would be
  0.96 m, with everything else error-free 1.01 m.
- [measured] Vertical: the only recording with a visible vertical drift, -0.083 m per 100 m of path (0.33 m rms when
  the alignment may not tilt, 0.15 m after the similarity alignment, which absorbs it as a tilt of 0.18 deg). Worth
  nothing in the score.
- [measured] Local scale: -0.4 % on average; excursions to -2..-4 % over 20 s near 165, 460, 585, 770 and 830 s
  (read off the fourth panel of `shape_2_11.png`).

The ten pieces that matter most ([measured] table from `dr_table.py`; "ATE after" is cumulative; scene from the images
[reading], only for the rows I looked at):

| # | time (s) | ATE after (m) | heading step (deg) | turn signed / abs (deg) | translation error along / across (m) | in a tag visit | obs per frame, left corner+photo, right | gyro mean / max (rad/s) | scene |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 600-610 | 1.59 | -0.48 | -384 / 628 | -0.07 / 0.00 | 1.0 | 78+249, 78+278 | 1.49 / 3.56 | bent over a tag on an open square, circling it; both cameras on asphalt and the wearer's feet |
| 2 | 770-780 | 1.30 | -0.42 | -156 / 314 | +0.01 / 0.00 | 0.8 | 57+243, 59+287 | 1.01 / 3.38 | arriving at a tag (second visit of AA1812), bending, a passer-by close |
| 3 | 700-710 | 1.08 | -0.30 | -338 / 534 | -0.12 / +0.07 | 1.0 | 80+237, 83+267 | 1.54 / 3.47 | bent over a tag on cobblestones, legs of other people in view (the 696-715 s stretch of DATA.md) |
| 4 | 830-840 | 0.87 | -0.45 | -202 / 295 | -0.29 / -0.02 | 0.7 | 55+226, 53+306 | 0.92 / 3.36 | walking across a square to a tag, turning and bending at the end |
| 5 | 670-680 | 0.69 | -0.22 | +15 / 139 | +0.17 / +0.02 | 0.0 | 54+188, 44+274 | 0.54 / 1.20 | walking head-up through a group of pedestrians on an open square |
| 6 | 580-590 | 0.57 | -0.32 | -105 / 326 | -0.02 / -0.01 | 0.5 | 52+254, 49+290 | 0.96 / 3.90 | not looked at |
| 7 | 980-990 | 0.48 | -0.41 | -42 / 514 | 0.00 / -0.02 | 0.0 | 56+226, 59+295 | 1.12 / 5.31 | not looked at |
| 8 | 1000-1010 | 0.43 | -0.35 | -250 / 478 | +0.02 / +0.05 | 1.0 | 80+244, 80+303 | 1.35 / 3.25 | not looked at |
| 9 | 680-690 | 0.38 | -0.10 | +131 / 589 | +0.11 / +0.19 | 0.0 | 71+209, 58+270 | 1.22 / 5.52 | not looked at |
| 10 | 1110-1120 | 0.34 | -0.47 | -93 / 392 | +0.05 / -0.07 | 0.0 | 53+204, 53+285 | 0.96 / 5.97 | not looked at |
| median of all pieces | | | 0.11 (abs) | -11 / 326 | 0.06 / 0.02 (abs) | 0.41 (mean) | 62+234, 63+309 | 0.90 / 3.36 | |

Exposure 0.0-0.2 ms and gain 1 throughout (daylight). Age of the photometric tracks in these pieces 0.7-1.3 s (median
of the recording 1.2 s). Nothing in the observation counts or the exposure singles these pieces out; what does is the
rotation (rank correlation of |heading step| with the absolute turn of the piece +0.23, with the mean angular rate
+0.20; with the observation counts -0.06..+0.16).

## 5. sequence_4_11 (low light; score 52.0, ATE 1.85 m)

Figures: `drift/shape_4_11.png`, `drift/map_4_11.png`, `drift/where_4_11.png`, `drift/img_4_11_*.png`.

- [measured] Heading error +4.02 deg at the end: about zero for 420 s, then +4 deg in 700 s. It is the recording in
  which the slow part matters too: +1.06 deg accrue while the yaw rate is below 30 deg/s.
- [measured] This is the recording on which the gyroscope scale is confirmed by a real run: O63g (batch adjuster's
  gyroscope matrix applied to the inputs) ends at +1.8 deg against the pseudo ground truth with ATE 1.07 m, and its
  turn coefficient drops from 0.73 to 0.24 +- 0.09 e-3 (x axis: 1.31 to 0.07). The prediction of `dr_gyro.py` for a
  pure scale correction is ATE 0.75-0.83 m, score 68-71.
- [measured] Exposure 14 ms and gain 15 in the median and in every piece listed (both at what looks like their limit; at 1.2 rad/s that
  is several pixels of blur [reading]). The photometric tracks are short: median age 0.6 s, and 0.1-0.4 s in the five
  worst pieces (daylight recordings: 1.2-1.5 s). The number of observations per frame does not drop (220-290
  photometric per camera).
- [measured] Vertical: no drift (+0.004 m per 100 m); two spikes of 0.4-0.8 m at 485 and 540 s are in the pseudo ground
  truth (the batch result shows them too, `shape_4_11.png`).
- [measured] Local scale against the pseudo ground truth is useless here (its own floor is 1.7 % rms); against the batch
  result 0.84 % rms.

| # | time (s) | ATE after (m) | heading step (deg) | turn signed / abs (deg) | translation error along / across (m) | in a tag visit | obs per frame, left corner+photo, right | photo track age (s) | gyro mean / max (rad/s) | scene |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 540-550 | 1.47 | +0.50 | +314 / 513 | -0.03 / 0.00 | 0.5 | 82+234, 82+272 | 0.2 | 1.22 / 3.56 | night, leaving a tag and turning round; dark ground, street lamps and lit windows |
| 2 | 480-490 | 1.16 | +0.45 | +336 / 581 | 0.00 / -0.01 | 0.0 | 87+238, 89+280 | 0.4 | 1.17 / 2.82 | night, a full turn on the spot next to a lamp; images nearly black between the lamps |
| 3-4 | 610-630 | 0.77 | +0.65 | +410 / 856 | -0.03 / -0.01 | 0.9 | 83+227, 80+252 | 0.1-0.4 | 1.24 / 4.79 | at a tag at night, a second person standing next to the wearer, then walking off |
| 5 | 900-910 | 0.64 | +0.32 | +267 / 584 | 0.00 / -0.04 | 1.0 | 74+221, 64+235 | 0.3 | 1.37 / 3.65 | not looked at |
| 6 | 710-720 | 0.56 | +0.25 | +30 / 262 | -0.05 / 0.00 | 0.1 | 71+229, 70+295 | 1.1 | 0.67 / 3.42 | not looked at |
| 7 | 790-800 | 0.51 | 0.00 | +1 / 120 | -0.29 / +0.03 | 0.0 | 71+228, 64+306 | 1.3 | 0.53 / 2.18 | not looked at (a scale error: 0.29 m short over 12 m) |
| 8 | 810-820 | 0.47 | +0.14 | +122 / 233 | -0.17 / -0.03 | 0.2 | 50+217, 62+287 | 0.6 | 0.69 / 1.86 | not looked at |
| 9 | 740-750 | 0.45 | -0.13 | -2 / 293 | -0.32 / -0.04 | 0.0 | 86+225, 73+282 | 1.1 | 0.71 / 2.24 | not looked at (scale: 0.32 m short over 14 m) |
| 10 | 910-920 | 0.40 | +0.21 | +274 / 470 | +0.02 / +0.01 | 1.0 | 75+228, 69+228 | 0.2 | 1.18 / 2.65 | not looked at |
| median of all pieces | | | 0.09 (abs) | +4 / 329 | 0.03 / 0.02 (abs) | 0.43 (mean) | 71+221, 71+289 | 0.6 | 0.89 / 2.97 | |

## 6. R_12_10cp (score 56.1, ATE 1.58 m)

Figures: `drift/shape_R_12.png`, `drift/map_R_12.png`, `drift/where_R_12.png`, `drift/img_R_12_*.png`.

- [measured] The clearest staircase: heading error -3.66 deg against the batch result (-2.8 against the pseudo ground
  truth), made in seven steps of 0.2-0.8 deg at 195, 225, 265, 315, 365, 665 and 715 s and flat in between
  (`where_R_12.png`, first two panels). Five pieces patched: ATE 0.33 m, score 86.9; ten: 92.8.
- [measured] The steps are outside the tag visits (-0.52 deg inside them, -3.14 outside): they happen while the wearer
  turns round just before reaching a tag or after leaving it. The largest: 660-670 s, -0.79 deg during a net turn of
  -410 deg in 10 s, head up, buildings and sky in view.
- [measured] The net rotation of this recording is small (-2.0 turns), so a constant rotation-proportional error
  predicts only -0.6 to -1.0 deg of the -3.7 (and `dr_gyro.py`'s correction gains nothing: ATE 1.49-1.53 m). The
  steps are larger than 1.4e-3 x turn: -0.79 deg for -410 deg is 1.9e-3; -0.50 deg for -134 deg and -0.37 deg for
  -26 deg (613 and 507 deg of absolute rotation) do not fit a scale at all. With a rate added to the regression:
  -0.17 +- 0.07 deg/min, i.e. something that is not proportional to the net turn accounts for more than half here.
  [reading] On this recording the error is tied to turning (absolute rotation, fast head motion) more than to the
  signed angle.
- [measured] O63g changes little here (heading -2.4 deg against the pseudo ground truth, ATE 1.34 m; x-axis
  coefficient 1.79 -> 1.27 e-3), although the batch adjuster's gyroscope scale for this recording is +1.46 e-3.
- [measured] Exposure below 1 ms, gain 1, observations steady (55-65 corners and 235-330 photometric per camera).

| # | time (s) | ATE after (m) | heading step (deg) | turn signed / abs (deg) | translation error along / across (m) | in a tag visit | obs per frame, left corner+photo, right | gyro mean / max (rad/s) | scene |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 660-670 | 1.26 | -0.79 | -410 / 464 | -0.02 / +0.02 | 0.0 | 58+252, 55+279 | 1.01 / 3.26 | more than a full turn on an open square, head up (buildings, sky), then walking to a tag |
| 2 | 220-230 | 0.93 | -0.50 | -134 / 613 | +0.10 / -0.08 | 0.0 | 58+254, 56+277 | 1.28 / 5.06 | turning next to a building site (large pipes), then crouching at a tag at 232 s |
| 3 | 310-320 | 0.67 | -0.37 | -26 / 507 | -0.09 / -0.01 | 0.0 | 58+234, 56+289 | 1.04 / 4.29 | looking around near a building and trees, then down to a tag with a second person crouching at it |
| 4 | 360-370 | 0.47 | -0.32 | -169 / 522 | -0.04 / +0.02 | 0.3 | 56+235, 64+300 | 1.05 / 5.15 | not looked at |
| 5 | 260-270 | 0.33 | -0.29 | -114 / 647 | +0.01 / +0.04 | 1.0 | 62+249, 67+327 | 1.46 / 3.81 | not looked at |
| 6 | 190-200 | 0.28 | -0.20 | -15 / 351 | -0.23 / -0.03 | 0.0 | 68+249, 52+290 | 0.80 / 3.18 | not looked at |
| 7 | 110-120 | 0.24 | -0.22 | -124 / 271 | +0.08 / +0.06 | 0.0 | 65+227, 55+310 | 0.66 / 4.43 | not looked at |
| 8 | 240-250 | 0.23 | -0.13 | -12 / 563 | -0.14 / 0.00 | 1.0 | 61+252, 67+329 | 1.42 / 2.71 | not looked at |
| 9 | 480-490 | 0.21 | +0.05 | +137 / 290 | +0.12 / 0.00 | 0.1 | 63+221, 64+305 | 0.69 / 3.68 | not looked at |
| 10 | 750-760 | 0.20 | +0.01 | -27 / 583 | -0.01 / +0.06 | 0.0 | 66+235, 65+295 | 1.21 / 5.80 | not looked at |
| median of all pieces | | | 0.06 (abs) | -6 / 398 | 0.04 / 0.02 (abs) | 0.38 (mean) | 60+237, 60+319 | 0.94 / 3.18 | |

## 7. The rotation-proportional part and the gyroscope scale

Figures: `drift/turn.png` (heading increment against signed rotation per 20 s window, one panel per recording),
`drift/gyro_scale.png` (the batch adjuster's gyroscope scale against time and what it predicts).
Script `dr_turn.py` (log `dr_turn_short.log`), `dr_gyro.py`, `dr_gscale.py`, `dr_tags.py`.

[measured]

| 1e-3 rad/rad | sequence_2_11 | sequence_4_11 | R_12_10cp | sequence_1_19 |
|---|---|---|---|---|
| P60d, heading increment per rotation about the vertical (batch reference) | +1.12 +- 0.12 | +0.73 +- 0.11 | +0.86 +- 0.15 | -0.43 +- 0.10 |
| the same against the pseudo ground truth | +0.89 +- 0.13 | +0.68 +- 0.11 | +0.76 +- 0.12 | -0.48 +- 0.11 |
| in windows during tag visits / elsewhere | 0.94 / 1.62 | 0.51 / 1.16 | 0.59 / 1.40 | -0.38 / -0.65 |
| by body axis x / y / z | 1.52 / 0.72 / 1.26 | 1.31 / 0.00 / 0.87 | 1.79 / 0.07 / -0.14 | -1.32 / 0.30 / -0.41 |
| share of the variance of the 20 s increments explained | 58 % | 46 % | 42 % | 31 % |
| batch adjuster, gyroscope scale minus factory x / y / z (median after 60 s) | 0.24 / 0.44 / 1.30 | 1.36 / 1.37 / 1.60 | 1.46 / 1.54 / 1.44 | -1.61 / -0.14 / -2.32 |
| O63g (that matrix applied beforehand): coefficient, x axis | 1.01, 1.36 | 0.24, 0.07 | 0.62, 1.27 | -0.23, -0.97 |
| earlier filter XG1: coefficient | 0.81 +- 0.15 (to 690 s; from an earlier pass, the current `dr_turn.py` skips runs that do not cover the recording) | 0.76 | 0.94 | -0.47 |
| SLAM Dunk causal VIO: coefficient | 1.21 +- 0.54 | 0.34 +- 0.33 | 1.53 +- 0.50 | -2.61 +- 0.43 |

Pooled over the three recordings of the first pair of glasses (165 windows, full 3x3 matrix): xx +1.41 +- 0.15,
yy +0.52 +- 0.35, zz +0.96 +- 0.26, off-diagonal terms not resolved (+-0.7 to 1.1); after O63g: xx +0.78 +- 0.16.

Heading error at the end of each filter run against the pseudo ground truth (deg; [measured] `dr_tags.log`):
sequence_2_11 P60d -5.08, A64p -5.02, O63g -4.91; sequence_4_11 P60d +3.45, C50d +3.94, A64p +3.75, O63g +1.77;
R_12_10cp P60d -2.77, C50d -2.52, A64p -2.53, O63g -2.41; sequence_1_19 P60d +0.92, C50d +0.99, C50h +0.83,
A64p +0.92, O63g +1.22. (C50d of sequence_2_11 and all O63t runs were incomplete when this was written.)

[reading]
- The sign per device, the size of the x-axis coefficient and the result of O63g on sequence_4_11 say that part of
  the heading error is the factory gyroscope scale, passed through because during a fast turn the filter has little
  else: in tag visits and for the y and z axes (head down, near ground in view) the coefficient is about half,
  i.e. vision corrects part of it there.
- It is not all of it. (a) The coefficient is not constant along a recording (sequence_2_11 by quarter: 0.8, 0.2,
  2.1, 2.2 e-3), and neither a constant nor the batch adjuster's time-varying scale reproduces the time course of the
  heading error (`gyro_scale.png`: the 20 s increments correlate at 0.58-0.66 with the prediction, the cumulative
  curves do not match; with the predicted error removed the ATE is 1.61 / 0.87 / 1.41 / 0.41 m). (b) O63g removes the
  x-axis coefficient on sequence_4_11 only; on R_12_10cp and sequence_1_19 two thirds of it stay, although the batch
  adjuster's scale there is as large. Either the matrix that `tools/oracle_inputs.py` applied on those two is not the
  one of `summary.txt` (they are the two recordings whose batch run has an `extrinsics_vs_time.csv`, i.e. possibly a
  different run: I did not check), or a second rotation-proportional error of the same sign remains. The candidate
  that is rotation-proportional and shared by all the causal systems is the camera model (angular scale of the factory
  intrinsics; the batch adjuster re-estimates it): the pending O63k run tests it. (c) On R_12_10cp more than half of
  the heading error is not proportional to the net turn.
- For sequence_2_11 the batch adjuster's own scale estimate (0.24, 0.44 for x, y, with a range of 1.1-1.4 over the
  recording) differs from the two other recordings of the same glasses (1.4-1.5): I would not use it as the truth for
  that recording, and O63g on it is not a test of the hypothesis.

## 8. The other systems (question 3)

Figures: `drift/cmp_heading.png` (heading error of the three systems against time), `drift/whatif.png` (ATE as
estimated / with heading / with heading and scale from the pseudo ground truth), `drift/where_*_vio.png`,
`drift/where_*_XG1.png`. Script `dr_cmp.py`, logs `dr_where_*_vio.log`, `dr_where_*_XG1.log`, `dr_shape.log`.

[measured]

| | sequence_2_11 | sequence_4_11 | R_12_10cp | sequence_1_19 |
|---|---|---|---|---|
| SLAM Dunk causal VIO: ATE, with heading, with heading + scale (m) | 7.27, 2.52, 1.09 | 7.63, 1.37, 0.73 | 5.72, 2.56, 1.80 | 2.99, 1.27, 0.39 |
| its heading error at the end (deg) | -12.9 | +15.5 | -10.7 | -2.7 |
| its local scale wander over 20 s (% rms) | 5.7 | 3.8 | 5.5 | 2.2 |
| its vertical drift (m per 100 m) | -0.36 | -0.15 | +0.08 | +0.24 |
| earlier filter XG1: ATE, with heading, with heading + scale (m) | 0.29, 0.17, 0.11 (to 690 s) | 3.59, 1.11, 0.45 | 3.44, 2.06, 0.22 | 0.83, 0.37, 0.12 |
| its heading error at the end (deg) | -1.5 (at 690 s) | +5.5 | -6.2 | +1.4 |
| its local scale wander over 20 s (% rms, against the pseudo ground truth) | 0.84 | 2.5 | 2.5 | 0.78 |
| correlation of the 10 s heading steps with P60d: XG1 / VIO | 0.81 / 0.24 | 0.72 / 0.23 | 0.88 / 0.37 | 0.83 / 0.27 |
| of the 10 worst pieces of P60d, the same or adjacent among the 10 worst of XG1 / VIO | 1 / 6 | 8 / 6 | 5 / 4 | 4 / 2 |

- The earlier filter has the same heading error as P60d, step for step (`cmp_heading.png`); on R_12_10cp and
  sequence_4_11 it had a scale problem on top (2.5 % wander; with heading alone corrected its ATE on R_12_10cp stays
  2.06 m), which P60d no longer has. That is where P60d's gain over XG1 on those two comes from.
- SLAM Dunk's VIO: same sign of the heading error as the filter on the three recordings of the first pair of
  glasses, three to four times larger, and it accrues it during slow motion as well (sequence_4_11: +8.0 deg while
  the yaw rate is below 30 deg/s); its heading steps are only weakly correlated with the filter's (0.23-0.37), though
  4-6 of the filter's ten worst pieces are among its own. Its scale wander alone would cost it 1-2 m.

## 9. The control points (question 4)

Script `dr_cp.py` (benchmark's functions; log `dr_cp.log`, numbers `dr_cache/cp_<seq>.json`). [measured]

| | sequence_2_11 | sequence_4_11 | R_12_10cp | sequence_1_19 |
|---|---|---|---|---|
| tags (score) | 18 (47.6) | 15 (52.0) | 10 (56.1) | 14 (80.2) |
| tag error: median / max (m) | 1.88 / 2.54 | 1.40 / 3.53 | 1.24 / 3.34 | 0.43 / 0.72 |
| tags within 0.5 m | 1 | 0 | 2 | 10 or 11 (one at 0.50) |
| mean abs(tag error - trajectory error at the visit) (m) | 0.03 | 0.07 | 0.03 | 0.01 |
| tags with more than one visit | 1 point (AA1812, two tag ids) | 0 | 0 | 0 |
| score with every tag from one visit only (longest / first / last) | 47.6 / 47.6 / 47.3 | 52.0 | 56.1 | 80.2 |
| score with only the tags of the first / second half of the recording | 92.9 / 71.6 | 93.3 / 75.8 | 64.4 / 83.4 | 99.2 / 96.8 |

- Which tags are far off: on sequence_2_11 all but AA3923 (0.34 m) and AA0349 (0.66 m) are beyond 1 m; the worst are
  those at the two ends and in the middle of the recording (0-140 s: 1.8-2.3 m; 460-720 s: 1.6-2.5 m; 1060-1175 s:
  2.4-2.5 m), which is what a heading error growing along the path does to a similarity fit. On sequence_4_11 the
  last tag (AA2918, 1079-1102 s) is 3.5 m off and the first two 2.0-2.4 m; on R_12_10cp the first (8868, 16-43 s)
  3.3 m. Detection times of every tag: `dr_cp.log` and the last panel of `shape_*.png`.
- Revisits: none to speak of. Every tag is detected in one interval of 15-40 s. AA1812 of sequence_2_11 is seen at
  588-611 s and 775-797 s; triangulated from each visit alone the two positions are 1.29 m apart (errors 2.07 and
  1.97 m), and the benchmark's 4 px consensus simply takes one of them. So "the score if every tag were seen in one
  short interval" is the score as it is: the loss is entirely global shape.
- The share of detections the benchmark's triangulation accepts (4 px) is low for many tags (0.05-0.2 for 9 of the 18
  on sequence_2_11, against 0.5-0.9 for others); the tag error still equals the trajectory error, so this costs
  nothing now. [reading] It says the poses within one 20 s visit are not consistent to 4 px for a point 1-2 m away
  (about 2-3 cm), which will start to matter above 95 points.
- Half-recording scores: over 8-10 minutes the filter is at 72-93 on the bad recordings: the error is a matter of
  duration and of the number of turn-arounds.

## 10. What I could not determine

- The cause of the heading error beyond "partly the factory gyroscope scale": why O63g removes the rotation-
  proportional part on sequence_4_11 only, whether the remainder is the camera model (O63k), a gyroscope scale that
  changes during the recording, or the visual update itself during fast turns (short tracks, new points without
  depth). The filter's own gyroscope-bias states (columns 12-17 of the trajectory files, by my reading of the values)
  were not analysed.
- Why the coefficient is four to ten times larger in the second half of sequence_2_11 than in its second quarter.
- Whether the part that is not proportional to the net turn (R_12_10cp; a rate of -0.17 +- 0.07 deg/min in the
  regression, +0.14 +- 0.08 on sequence_4_11) is a drift in time or an effect of absolute rotation: with 50-60
  windows per recording the two cannot be separated, and the wearer stands still for less than 90 s per recording, so
  "does it drift while standing" has no answer in these data.
- Where the scale error (0.7-0.8 % rms, worth 4-12 points once the heading is right) is made.
- The scenes of 18 of the 30 worst pieces (marked "not looked at"); I looked at 11 contact sheets (12 pieces).
- On R_12_10cp, which of the two references has the better heading locally: the scores say the pseudo ground truth
  (88.5 against 80.1), so the step sizes quoted for that recording (taken against the batch result) may be off by a
  few tenths of a degree; the staircase is in both.
- The numbers are one run per configuration; the repeatability across configurations (P60d, A64p, C50d) is 0.1-0.5 deg
  of final heading.

## 11. Files

- Scripts (`out/jobs/`): `dr_lib.py` (loading, alignment, heading error), `dr_explore.py`, `dr_body.py`,
  `dr_shape.py` (question 1, what-if trajectories), `dr_where.py` + `dr_where_all.sh` (question 2), `dr_obs.sh`
  (observation counts per frame from the `.obs` files), `dr_sheets.py` (image contact sheets), `dr_cmp.py`
  (question 3), `dr_cp.py` (question 4, benchmark's environment), `dr_turn.py` (+ `dr_patch1.py`, a one-off edit of
  it kept for the record), `dr_gyro.py`, `dr_gscale.py`, `dr_tags.py`, `dr_halves.py`, `dr_table.py`,
  `dr_score.sh` / `dr_score_whatif.sh` / `dr_score_all.sh` (benchmark scores of the constructed trajectories),
  `dr_ls*.sh` (inventories).
- Constructed trajectories and the benchmark's outputs: `out/jobs/dr_score/` (`<seq>_P60d_pgt_{none,h,s,v,hs,hsv}`,
  `_batch_{h,hs}`, `_patch{3,5,10}`, `_{gm,gs,gd}`; `_gt` was written by `dr_gscale.py` and not scored), scores in
  `scores_all.txt` (`scores_whatif.txt` is the first pass, before the body-frame fit was added: same numbers within
  0.5 points).
- Figures (`report/drift/`): `shape_*`, `map_*`, `where_*`, `img_*`, `turn.png`, `gyro_scale.png`, `cmp_heading.png`,
  `whatif.png`.
