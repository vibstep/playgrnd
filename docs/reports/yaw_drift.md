# Heading drift in turns: what it follows, a 5-minute turn test, and what the test says about the cause

2026-11-24. Estimator binary `build/srif_u1` (frozen), reference configuration of `srif/run.sh`. No source was
changed and nothing was built. Scripts `out/jobs/yw_*`, `tools/turntest.sh`; runs `out/srif/*_YW*`; clip tracks
`data/lamaria/<seq>yw<id>*`; figures `report/yaw/`; logs `out/jobs/yw_*.log`, status `out/jobs/yw_status.txt`.

Every statement is marked **[measured]** (a number computed here; the script or log is named) or **[reading]** (my
interpretation). Heading errors are "estimate minus reference", positive counter-clockwise seen from above; a
positive error per signed turn means the estimate turns too much. "Glasses A" = the device of all recordings except
sequence_1_19 / 1_20 ("glasses B"; told apart by the factory focal lengths: glasses A 241.60 / 241.33 px, glasses B
242.06 / 241.68 px [measured, `raw/aria_cal.txt`]).

## 1. Conclusions

1. **The drift follows the net rotation, not the length.** [measured] No recording is a loop or an out-and-back
   (the end is 190-760 m from the start in all of them); what sets the two "A to B" recordings apart is that their
   wearer made -26 and -33 net full turns (turn-arounds at the tags mostly clockwise) where the others made -11 to
   +9. Our heading error per signed turn is +0.07 to +0.56 deg on every recording of glasses A and -0.15 / -0.19 deg
   on glasses B, so 3_18 and 3_17 end at -15 and -13 deg, 2_11 at -5 deg. Over the 11 recordings with control
   points the heading error at the end correlates with the net rotation (0.76) and with the excess of turn-arounds of
   one sense (0.84), weakly with duration (0.52) and path length (0.37); the score follows (heading error x extent
   of the path) at 0.95.
2. **The turn term is calibration that moves with temperature.** [measured] The batch system's gyroscope scale on
   glasses A is 2.2e-3 above factory in the first seconds (14 C), 1.4e-3 at 28 C, 0.2-0.4e-3 at 40 C, and its focal
   length +0.05 px at 28 C, +0.66 px (2.7e-3) at 40 C; on glasses B the gyroscope x and z scales and the focal
   lengths are 1.2-2.3e-3 off with the other sign. Each predicts 0.45-1.0 deg per turn with the sign we measure on
   that device. With the batch calibration applied
   to the inputs the turn test's error on glasses B falls from 0.30 to 0.03 deg (nothing left) and on glasses A from
   0.51 to 0.28 deg. Which sensor carries a given turn depends on the head: level and in daylight the images carry
   0.6-0.75 of the heading change (focal-length error passes), at night the gyroscope 0.45-0.6, and with the head
   down neither scale matters (below 0.1 each), which is why equal rotations give a step in one place and none in
   another.
3. **The turn test reproduces the full runs and takes five minutes.** [measured] 28 clips of 41 s on seven
   recordings of both glasses; heading change across a 30 s window against the batch result. Clip runs against the full-length run on the same windows: rms
   difference 0.10 deg (the reference cancels in it); summary 0.506 deg mean |error|, +0.46 and -0.21 deg per turn
   on the two glasses. Rounding samples: 0.506, 0.504, 0.502. 230-340 s per configuration within 4 threads
   (the seven full runs: 30-40 min). Needs a warm start (state of the full run at the first frame): from the
   tracker's own header 6 of 28 clips run away. With it a lead of 3 to 40 s
   before the window gives nearly the same step; 10 s is used.
4. **What moves it** (mean |error|, reference configuration 0.506 on 28 clips / 0.438 on the 24 with a batch
   calibration) [measured]: batch calibration applied 0.194 (gyroscope matrix alone 0.335, intrinsics alone 0.275);
   focal states 0.258, focal + gyroscope matrix states 0.225 (but 2 and 1 clips run away); an inertial time shift of
   +1 / -1 ms 0.438 / 0.527 (single clips move by 0.1-0.3 deg); corner tracks only 0.634 (worse); more weight on the
   images 0.57 (worse). Also worse: no latents 0.616 (the steps at fast head motions
   grow), no stereo share of the photometric points 0.622, one camera 0.530, 20 Hz tracks 0.535, seven keyframes
   without latents 0.527.
   **What does not** (within 0.01 deg, largest change of a clip 0.06 deg = the rounding scatter): current Jacobians
   instead of first-estimate ones (`FEJ=0 RELIN=2`: 0.502). Likewise the inertial rows projected off
   the heading direction (`FEJOC=1`: 0.506; the leak is there, 0.2-3.8 % of the rows' attitude sensitivity, and does
   not matter), three iterations per solve (0.503), sixty latents instead of thirty (0.495), photometric points
   without the corner tracks (0.482 against 0.490 on the same clips). The gyroscope-matrix state alone (0.514) and the time-offset states (0.533) do not help
   within a clip.
5. **What is left** [measured]: with the oracle calibration 0.19 deg (glasses A 0.28): steps of
   0.3-0.5 deg at head motions of 200-300 deg/s on R_12 and 2_11 that no calibration variant changes (cause not
   determined; 1 ms of timing moves them by as much; the time-offset state settles at +0.7 to +1.7 ms in nine of
   the sixteen daylight clips of glasses A, with factory and with batch calibration alike, and at zero at night and
   on glasses B, yet following it makes the heading worse and the opposite shift makes it better: section 5.2),
   and, seen on the full-length runs once the states remove the
   turn term, **a steady negative rate on the daylight recordings of glasses A** (-0.15 to -0.16 deg/min on
   sequence_2_11 with the states; +0.13 at night, about zero on glasses B; cause not determined). The second is why
   the focal states lose on sequence_2_12: it ends at -5 deg with them, the turn term no longer cancelling the rate.
6. **Fix first** [reading]: (1) calibration states (focal lengths, gyroscope matrix) that are on from the first
   second and do not make the start fragile, with a prior that follows the temperature; (2) the steady rate, which
   needs its own test (windows without net rotation, section 7); (3) fast head motions, together with the timing and
   exposure work. The estimator's linearization is not where the heading steps come from.

## 2. The recordings: categories, kinds of trajectory

From the paper (arXiv 2509.26639, HTML version, Tables 7 and 10-12, Appendix A) and the dataset pages
(lamaria.ethz.ch, `slam_datasets`, `slam_documentation`), read on 2026-11-24:

- **Main set (63 test recordings) and additional set (10 training recordings, two per challenge).** The categories
  short / medium / long are defined by the **number of control points** (up to 15 / 16-22 / more than 22), not by
  duration or length; low light and moving platform are grouped first, whatever their number of control points.
  The name prefix is the group: 1 short, 2 medium, 3 long, 4 low light, 5 moving platform (follows from the tables;
  not stated in prose). Durations 5 to 48 minutes.
- **Motion type per recording** (paper, Appendix A): `rw` random walking, `a_b` "connect two distant areas", `dma`
  "densely mapping an area". Ours: sequence_1_19, 1_20 `rw`; 2_11, 2_12, 4_10, 4_11 `dma`; 3_17, 3_18 `a_b`;
  sequence_1_1 (test) `dma`, hand-held.
- **Controlled set R_xx (training).** Levels I-III are *not worn*: the glasses sit on a carton platform ("platform-based
  data, with controlled motion"): R_01-R_03 in-plane rotation only, R_04-R_07 in-plane and out-of-plane rotation,
  R_08-R_10 fast motion. Level IV (R_11_5cp, R_12_10cp, R_13_15cp) is egocentric with 5 / 10 / 15 control points.
  The benchmark's reference for levels I-III is its pseudo ground truth (no control points).
- **Control points**: surveyed "urban features such as marked stones or metal bolts sealed in cement", on average
  every 35 m, 5 to 30 per recording; a helper puts an AprilTag on the point shortly before the wearer arrives; the
  point must be "observed from different angles". Not stated: indoor / outdoor per recording (only flags for
  "indoor-outdoor transition" in tables I could not retrieve row by row), stairs, how the wearer moves at a tag,
  the number of devices. [measured, `drift_analysis.md` section 9] every tag is seen in one interval of 15-40 s and
  tag visits take 39-44 % of the time; in the images the wearer bends over the tag and walks around it.
- **Score**: piecewise linear in the horizontal error of each control point after a similarity fit (5 cm 100, 20 cm
  90, 50 cm 75, 1 m 60, 2 m 40, 5 m 20, 10 m 0). Pseudo ground truth: a trajectory refined with control
  points, re-detected features and inertial terms; stated accuracy about 20 cm in position; **no statement on its
  orientation accuracy**. The paper says nothing about heading drift; it says the intrinsics vary with
  temperature over long recordings and that keeping the factory
  calibration "leads to a large decrease in pose accuracy".

Motion of every recording we have a result for (run `E2`; sequence_1_1: `S1r`), from the reference trajectory (path,
net displacement start to end, extent = horizontal radius of gyration, climb = range of height) and from our own
10 Hz attitudes (rotation about the vertical; a turn-around = at least 150 deg of net heading change within 10 s,
counted without overlap). [measured, `yw_t1.py`, `yw_t1.log`]

| recording | glasses | category, motion | ref | min | path m | net m | extent m | climb m | rotation: abs / net (turns) | turn-arounds (+ / -) |
|---|---|---|---|---|---|---|---|---|---|---|
| R_01_easy | A | controlled, platform I | aria | 2.4 | 163 | 1 | 8 | 1 | 9 / +1.8 | 10 (6 / 4) |
| R_02_easy | A | controlled, platform I | aria | 2.5 | 180 | 119 | 41 | 2 | 5 / -0.3 | 0 (0 / 0) |
| R_03_easy | A | controlled, platform I | aria | 2.6 | 198 | 5 | 6 | 1 | 14 / +1.0 | 15 (8 / 7) |
| R_04_medium | A | controlled, platform II | aria | 4.4 | 316 | 66 | 49 | 9 | 18 / +0.6 | 0 (0 / 0) |
| R_05_medium | A | controlled, platform II | aria | 5.1 | 466 | 62 | 32 | 7 | 32 / +0.3 | 9 (6 / 3) |
| R_06_medium | A | controlled, platform II | aria | 6.5 | 617 | 104 | 91 | 13 | 39 / +1.4 | 19 (11 / 8) |
| R_07_medium | A | controlled, platform II | aria | 6.7 | 604 | 64 | 79 | 7 | 32 / +1.4 | 3 (1 / 2) |
| R_11_5cp | A | controlled, egocentric IV | pgt | 8.0 | 476 | 262 | 92 | 11 | 53 / +1.2 | 42 (22 / 20) |
| R_12_10cp | A | controlled, egocentric IV | pgt | 16.9 | 1013 | 610 | 192 | 19 | 110 / -2.0 | 104 (51 / 53) |
| R_13_15cp | A | controlled, egocentric IV | pgt | 23.4 | 1172 | 209 | 105 | 29 | 129 / -3.5 | 101 (47 / 54) |
| sequence_1_19 | B | short, rw | pgt | 15.3 | 1002 | 304 | 128 | 14 | 100 / -2.2 | 83 (38 / 45) |
| sequence_1_20 | B | short, rw | pgt | 16.9 | 1147 | 188 | 98 | 9 | 115 / +2.4 | 88 (48 / 40) |
| sequence_2_11 | A | medium, dma | pgt | 19.8 | 1297 | 390 | 118 | 16 | 114 / -10.8 | 91 (34 / 57) |
| sequence_2_12 | A | medium, dma | pgt | 27.9 | 2076 | 698 | 212 | 31 | 145 / +2.8 | 110 (58 / 52) |
| sequence_3_17 | A | long, a_b | pgt | 29.9 | 1991 | 758 | 233 | 49 | 179 / -32.7 | 138 (32 / 106) |
| sequence_3_18 | A | long, a_b | pgt | 28.2 | 1692 | 694 | 228 | 46 | 171 / -25.5 | 122 (36 / 86) |
| sequence_4_10 | A | low light, dma | pgt | 23.7 | 1454 | 301 | 194 | 29 | 126 / -7.9 | 114 (48 / 66) |
| sequence_4_11 | A | low light, dma | pgt | 18.8 | 1097 | 625 | 181 | 28 | 106 / +5.3 | 99 (57 / 42) |

What kind of trajectory each is [measured from the table; the labels are the paper's]:

- **None is an out-and-back or a closed loop**: the end is 190-760 m from the start in every worn recording
  (net displacement 16-60 % of the path). The `a_b` recordings are the longest in net displacement (694, 758 m) but
  2_12 (698 m), 4_11 (625 m) and R_12 (610 m) are not far behind, so "A to B" does not single them out by shape.
- What does single out the two `a_b` recordings is the **net rotation: -25.5 and -32.7 full turns**, against -11 for
  2_11 and within +-9 for the others, although the absolute rotation per minute is the same everywhere (5-7 turns per
  minute). The wearer of 3_17 / 3_18 turns around 86-106 times clockwise and 32-36 times counter-clockwise.
- The platform recordings R_01-R_07 are short (2.4-6.7 min, extent 6-91 m) and have at most 1.8 net turns.
- Height range: 9-16 m for the short ones, 28-49 m for 2_12, 3_17, 3_18, 4_10, 4_11, R_13 (slopes or stairs: the
  data do not say which).

## 3. What the heading error follows (full-length runs, nothing new was run)

Heading error = rotation about the vertical in
`R_ref R_est^T`, 5 s running median at the keyframes of the pseudo ground truth; "per signed turn" = least squares
through the origin of its 20 s increments against the signed rotation made; "rate" = the constant of the same fit with
a constant added. ATE after similarity alignment; "with reference heading" = every step of the estimate turned back
by the heading error at that time (as `drift_analysis.md`). Scores: the stored benchmark numbers. [measured,
`yw_t1.py`, `yw_md.py`; reference `pgt` = pseudo ground truth, `aria` = the benchmark's reference trajectory for
R_01-R_07]

| recording | ours: heading at end (deg) | largest | per signed turn (deg) | rate (deg/min) | ATE m | ATE with reference heading | score |
|---|---|---|---|---|---|---|---|
| R_01_easy | +0.84 | 0.91 | +0.25 +- 0.05 | +0.20 +- 0.09 | 0.08 | 0.05 | - |
| R_02_easy | +0.03 | 2.04 | +3.63 +- 1.24 | -0.48 +- 0.63 | 0.06 | 0.06 | - |
| R_03_easy | -0.11 | 0.50 | +0.29 +- 0.07 | -0.17 +- 0.08 | 0.05 | 0.05 | - |
| R_04_medium | +0.82 | 0.96 | +0.03 +- 0.41 | +0.42 +- 0.25 | 0.17 | 0.14 | - |
| R_05_medium | +0.55 | 0.69 | +0.23 +- 0.16 | +0.14 +- 0.13 | 0.20 | 0.20 | - |
| R_06_medium | +2.17 | 2.32 | +0.58 +- 0.33 | +0.31 +- 0.12 | 0.64 | 0.12 | - |
| R_07_medium | +3.63 | 3.87 | +0.38 +- 0.25 | +0.54 +- 0.16 | 0.72 | 0.28 | - |
| R_11_5cp | -0.36 | 1.14 | +0.14 +- 0.09 | -0.10 +- 0.10 | 0.16 | 0.16 | 98.0 |
| R_12_10cp | -2.38 | 2.61 | +0.28 +- 0.05 | -0.11 +- 0.07 | 1.38 | 0.28 | 58.9 |
| R_13_15cp | +0.71 | 1.09 | +0.07 +- 0.04 | +0.04 +- 0.05 | 0.65 | 0.33 | 79.1 |
| sequence_1_19 | +0.86 | 1.11 | -0.19 +- 0.04 | +0.04 +- 0.07 | 0.43 | 0.16 | 80.9 |
| sequence_1_20 | +1.11 | 1.28 | -0.15 +- 0.05 | +0.09 +- 0.06 | 0.33 | 0.18 | 85.7 |
| sequence_2_11 | -5.26 | 5.67 | +0.35 +- 0.06 | -0.01 +- 0.12 | 2.09 | 0.53 | 45.6 |
| sequence_2_12 | +0.45 | 3.40 | +0.37 +- 0.04 | -0.00 +- 0.08 | 2.39 | 0.89 | 43.5 |
| sequence_3_17 | -12.82 | 13.08 | +0.45 +- 0.04 | +0.08 +- 0.09 | 8.39 | 0.39 | 19.6 |
| sequence_3_18 | -15.14 | 15.32 | +0.56 +- 0.04 | -0.02 +- 0.10 | 7.83 | 0.44 | 27.3 |
| sequence_4_10 | +1.49 | 1.92 | +0.17 +- 0.04 | +0.14 +- 0.07 | 0.63 | 0.53 | 83.1 |
| sequence_4_11 | +3.72 | 3.82 | +0.26 +- 0.04 | +0.12 +- 0.08 | 1.92 | 0.52 | 51.4 |

1. **The drift does not follow length or duration; it follows the net rotation, with a coefficient that belongs to
   the device and the day.** [measured] Rank correlations over the 11 recordings with control points
   (`yw_t1.log`): heading error at the end against duration 0.52, path length 0.37, absolute rotation 0.40, number
   of turn-arounds 0.55, **net rotation 0.76, excess of turn-arounds of one sense 0.84**. The two `a_b` recordings end
   at -12.8 and -15.1 deg because they hold -33 and -26 net turns at +0.45 and +0.56 deg per turn (product: -14.7 and
   -14.2 deg); sequence_2_11: -10.8 turns x 0.35 = -3.8 of -5.3 deg. The coefficient is positive on every recording
   of glasses A (+0.07 to +0.56) and negative on both of glasses B (-0.15, -0.19).
2. **The score follows heading error times extent.** [measured] ATE and (100 - score) correlate at 0.95 with (rms
   heading error x radius of gyration), at 0.85-0.89 with duration and net displacement, at 0.71-0.76 with path
   length. With the heading taken from the reference the ATE of every recording is 0.16-0.89 m (3_17: 8.39 -> 0.39 m;
   3_18: 7.83 -> 0.44 m). [reading] Length matters only as the lever arm of the heading error and as the time
   in which net turns can add up; a long recording with balanced turns would not drift this way (R_13: 23 min,
   -3.5 net turns, +0.07 deg per turn, heading +0.7 deg at the end, score 79).
3. **Besides the turn term there is a part that does not follow the net rotation**: R_12 (-2.4 deg at the end with
   only -2.0 net turns), 4_11 (+3.7 deg, +5.3 turns x 0.26 = +1.4), 4_10, 1_20, 2_12 (largest excursion 3.4 deg, end
   +0.45). [measured] Over all consecutive 3 s pieces of nine recordings (`yw_whip.py`, `yw_whip.log`), after
   removing the turn term, the heading steps are somewhat smaller with focal and gyroscope states (`Kfg`) than in the
   reference configuration, and they grow with the largest angular rate in the piece; pieces with a peak above
   200 deg/s are a small part of the pieces and hold a larger part of the summed squared step.
4. **The platform recordings R_06, R_07 drift at +0.3 / +0.5 deg/min against their reference without net turns**
   (+2.2 and +3.6 deg in 6.5 min, ATE 0.64 -> 0.12 and 0.72 -> 0.28 m with the heading corrected). [measured] Their
   batch calibration is far from factory (R_06: gyroscope scales +2.8, +3.4, +2.6 e-3, `yw_gsc.log`). [reading]
   These are the level II recordings with deliberate out-of-plane rotation; I did not analyse them further (no
   independent reference there).

### 3.1 All 30 s windows of the full-length runs, by body axis and by head attitude

Every consecutive 30 s window of the recordings with a batch result (no selection; glasses A: R_11, R_12,
sequence_2_11, 4_11; glasses B: sequence_1_19, 1_20), heading-change error of the stored runs `E2` (reference
configuration), `Kf` (focal lengths as states), `Kg` (gyroscope matrix), `Kfg` (both), regressed on the rotation
about the vertical made in the window, on its parts by the body axis that measured it (x is the axis nearest the
vertical when the head is level), and on its parts by head attitude (level: vertical within 37 deg of body x) and
yaw rate (fast: above 45 deg/s). Deg per full turn. [measured, `yw_win.py`, `yw_win.log`]

| glasses, run | windows | rms error (deg) | per turn | x | y | z | level slow | level fast | head down slow | head down fast | rms left |
|---|---|---|---|---|---|---|---|---|---|---|---|
| A, Kg (R_12, 2_11, 4_11) | 109 | 0.308 | +0.27 +- 0.03 | +0.38 +- 0.07 | +0.17 +- 0.06 | +0.27 +- 0.08 | +0.38 +- 0.26 | +0.36 +- 0.08 | -0.11 +- 0.25 | +0.30 +- 0.06 | 0.24 |
| B, E2 | 63 | 0.160 | -0.15 +- 0.04 | -0.45 +- 0.04 | +0.03 +- 0.06 | -0.04 +- 0.05 | -0.46 +- 0.12 | -0.40 +- 0.04 | +0.10 +- 0.10 | -0.08 +- 0.04 | 0.09 |
| B, Kf | 63 | 0.091 | -0.02 +- 0.03 | -0.12 +- 0.04 | +0.07 +- 0.06 | -0.02 +- 0.05 | -0.03 +- 0.11 | -0.12 +- 0.04 | +0.04 +- 0.09 | +0.00 +- 0.03 | 0.08 |
| B, Kfg | 63 | 0.088 | +0.07 +- 0.02 | +0.11 +- 0.04 | +0.02 +- 0.06 | +0.08 +- 0.05 | +0.16 +- 0.11 | +0.09 +- 0.04 | +0.08 +- 0.09 | +0.05 +- 0.03 | 0.08 |

Glasses A per recording (turn term per full turn, and its parts measured by the body x and y axes; standard errors
0.04-0.07 on the turn term, 0.08-0.17 on x, 0.06-0.15 on y):

| recording | `E2`: per turn, x, y | `Kf`: per turn, x, y | `Kfg`: per turn, x, y |
|---|---|---|---|
| R_11_5cp | +0.15, +0.23, +0.12 | +0.17, +0.41, +0.05 | +0.10, +0.30, +0.04 |
| R_12_10cp | +0.34, +0.59, +0.06 | +0.26, +0.49, +0.11 | +0.17, +0.31, +0.01 |
| sequence_2_11 | +0.34, +0.33, +0.35 | +0.10, -0.09, +0.23 | +0.11, -0.03, +0.21 |
| sequence_4_11 | +0.26, +0.45, +0.03 | +0.27, +0.45, +0.10 | +0.05, -0.02, -0.01 |

- [measured] With the focal lengths as states the turn term of sequence_2_11 falls from 0.34 to 0.10 deg per turn
  and its x part vanishes; what stays is the y part (+0.21 to +0.23), i.e. fast rotations with the head down. On
  R_11, R_12 and 4_11 the focal states alone change little; focal lengths and gyroscope matrix together lower the
  term on all four recordings. The gyroscope matrix alone does little on two of its three recordings (2_11: worse;
  R_12: 0.34 -> 0.31) and removes the term on 4_11 (0.26 -> 0.07).
- [measured] On glasses B the turn term is the x axis alone (-0.45) and the focal states remove it (-0.12; with the
  gyroscope matrix it overshoots to +0.11).
- By yaw rate alone (bins 0-30 / 30-90 / 90-150 / above 150 deg/s, `YW_BINS=30,90,150 yw_win.py`): glasses B, E2
  -0.03 / -0.11 / -0.17 / **-0.56 +- 0.11**: on B the term is carried by the fastest turns (and `Kf` leaves
  -0.25 +- 0.07 there, `Kfg` +0.07).

### 3.2 The calibration moves with temperature, and by as much as the turn term needs

The batch system's calibration per 5 s window against the factory values (`calib_vs_time.csv`; [measured],
`yw_gsc.py`, `yw_gsc.log`). "Predicted" = the heading error per full turn if the estimate followed that sensor
alone with its factory calibration: gyroscope (scale - factory) x 0.36 deg per 1e-3; camera (df / f) x 360 deg for a
rotation across the optical axis.

| recording | temperature first window -> median (C) | gyroscope scale - factory, x y z (1e-3), median | at the first window | focal length change, left / right (px) | predicted, gyroscope x y z (deg/turn) | predicted, camera | measured E2, x y z |
|---|---|---|---|---|---|---|---|
| R_11_5cp (A) | 13.9 -> 27 | +1.52 +1.72 +1.36 | +2.23 +2.71 +1.53 | -0.10 / -0.15 | +0.55 +0.62 +0.49 | -0.15 / -0.22 | +0.23 +0.12 +0.13 |
| R_12_10cp (A) | 14.7 -> 28 | +1.46 +1.54 +1.44 | +2.18 +2.56 +1.89 | +0.05 / +0.03 | +0.53 +0.56 +0.52 | +0.08 / +0.04 | +0.59 +0.06 +0.23 |
| sequence_4_11 (A, night) | 15.6 -> 32 | +1.36 +1.37 +1.60 | +2.39 +1.87 +1.89 | +0.03 / +0.02 | +0.49 +0.49 +0.58 | +0.04 / +0.03 | +0.45 +0.03 +0.27 |
| sequence_2_11 (A, sun) | 24.9 -> 40 | +0.24 +0.44 +1.30 | +1.13 +1.35 +1.48 | +0.66 / +0.53 | +0.09 +0.16 +0.47 | +0.98 / +0.78 | +0.33 +0.35 +0.34 |
| sequence_1_19 (B) | 7.7 -> 22 | -1.61 -0.14 -2.32 | -2.48 -1.00 -3.62 | -0.48 / -0.30 | -0.58 -0.05 -0.84 | -0.72 / -0.45 | -0.43 +0.02 -0.07 |
| sequence_1_20 (B) | 9.2 -> 22 | -1.34 +0.28 -1.97 | -2.40 -0.04 -3.33 | -0.42 / -0.32 | -0.48 +0.10 -0.71 | -0.63 / -0.48 | -0.49 +0.06 -0.04 |

- [measured] On one device the gyroscope scale of the x and y axes differs by 1.1-1.2e-3 between a recording at 28 C
  and one at 40 C, and by 0.7-1.0e-3 between the cold first window and the warm state of the same recording; the
  focal length by 0.6 px (2.5e-3) between 28 C and 40 C. Within a recording both are smooth (window-to-window steps
  about 0.01e-3 and 0.004e-3). The temperature is that of the left camera as logged in the batch table; I did not
  fit a temperature law (six recordings, two devices).
- [reading] Both errors have the sign of the measured term on each device (A: both positive; B: both negative), and
  the measured x coefficient lies between the two predictions, or within its standard error of the nearer one, on
  every recording. A fixed calibration, factory or
  any other, is off by about 1e-3 = 0.36 deg per turn somewhere; the states have to follow the temperature, and
  from the first minute (the calibration at the start is the farthest from the settled one).

## 4. The turn test

`tools/turntest.sh <tag> [ENV=val ...]` (its head is the manual).

**Clips.** 28 clips on seven recordings: sequence_1_19, 1_20 (glasses B), 2_11, 4_11, R_12, R_11, 3_18 (glasses
A), four each. A clip is a 30 s metric window; the tracks start 10 s before it and end 1 s after (41 s, 410 frames
at 10 Hz, on the same images as the full-length run). Choice (`yw_select.py`, frozen in `out/jobs/yw_clips.txt` by
`yw_mkclips.py`): every 30 s window of the full-length reference run `E2` was scored (5 s grid); per recording the
windows with the largest heading-change error were taken without overlap (kind **S**, 21 clips, for net rotations
of 43-651 deg), and one or two windows with a large net rotation (94-814 deg) and a small error (kind **N**, 7
clips). Windows on which the references disagree by more than 0.2 deg were not taken.
[reading] The S clips are selected on our own error, so they overstate our typical 30 s error (section 3.1); the
test is for comparing
configurations of our estimator on fixed data, not for an absolute comparison with other systems.

**Metric (no global alignment).** `E(t) = R_ref(t) R_est(t)^T` at the frames of the run that coincide with a
reference instant (the estimate is never interpolated), averaged over the first and the last 3 s of the window;
`D = E_end E_start^T`; heading-change error = `-yaw(D)`, full relative-rotation error = `angle(D)`. A constant
rotation between the two worlds cancels. Reference: the batch result. All
references are brought once to the body frame of the pseudo ground truth (`yw_lib.load_refs`: the batch result's IMU
frame is turned by 0.2-0.4 deg against it, its world tilted by 0.6-6 deg). The
reference side is cached (`yw_clipref.py` -> `yw_clipref.json`), so a table takes seconds.
Summary numbers: **mean |heading-change error| over the clips**, and the **error per full signed turn** per pair of
glasses (least squares through the origin against the signed rotation about the vertical in the window).

**How good the reference is on these windows.** [measured, `yw_refcmp.py`] Heading change of one reference minus
another across the 30 s windows: batch - pseudo ground truth 0.087 rms (24 windows, largest 0.18). The pseudo
ground truth has 7 keyframes in 3 s and is the noisiest.

**Does a clip reproduce the full-length run?** [measured, `yw_tt.py`, `yw_fig2.py`] Clip runs against the
full-length run `E2` on the same 28 windows: rms difference 0.10 deg, largest 0.24 deg (the reference cancels in
the difference); summary of the clips 0.506 deg, per turn +0.46 +- 0.09 (A) and -0.21 +- 0.06 (B). Frame by frame, without any reference (`yw_cmp.py`, first
trial clip): the heading of a clip run differs from that of the full run by a constant within +-0.03 deg from 10 s
after its start, through two heading steps of +0.35 and -0.31 deg. [reading] The heading steps are made by the 30 s
of data they happen in; what the filter has accumulated before (prior block, latents, biases beyond what 10 s
restore) does not make them. This is the property that makes a short test possible, and it already says that the
long-term state of the filter (the "yaw information leak" of the block) is not what produces a step.

**Rounding scatter.** [measured] Three rounding-level samples (default, `ROWCHUNKS=0`, `SIMD=0`): 0.506, 0.504,
0.502 deg; clip by clip the samples differ by 0.02 deg rms, at most 0.06 deg. A change of the summary number of
0.01 deg is outside the scatter; a clip that moves by more than 0.06 deg has moved.

**Start-up.** [measured] (a) Cold start, as the tracker writes the header (zero velocity, attitude from the
accelerometer over +-1 s): with `VEL0=0.1` of `run.sh` the first trial ran away at once (the wearer walks at
1.7 m/s); with `VEL0=2`, 22 of 28 clips run and 6 run away (speed 20-66 m/s; the tracker reports the tilt off by
2-6 deg at those starts). (b) Warm start (default): the tracks' header gets velocity, attitude and biases of the
full-length run at that frame (`yw_warm.py`, table `yw_init.txt` frozen from `E2`), priors as `run.sh`: 28 of 28 run.
On the 22 clips that run both ways the two starts give the same error within 0.03 deg rms (largest 0.07 deg).
(c) Lead time [measured, `yw_leadtab.py`, clip list `yw_clips_lead.txt`, tag `lead`]: windows of the turn test with
tracks that start 3, 5, 10, 20 and 40 s before the window (warm start each time):

| clip | full run | 3 s | 5 s | 10 s | 20 s | 40 s |
|---|---|---|---|---|---|---|
| sequence_1_19 clip 2 | -0.31 | -0.24 | -0.22 | -0.22 | -0.25 | -0.23 |
| sequence_1_20 clip 3 | -0.36 | | -0.39 | -0.40 | -0.39 | |
| sequence_2_11 clip 5 | -1.20 | -1.45 | -1.42 | -1.40 | -1.38 | -1.22 |
| sequence_4_11 clip 3 | +0.72 | +0.59 | +0.59 | +0.78 | +0.79 | +0.77 |
| R_12_10cp clip 5 | -0.83 | -0.80 | -0.83 | -0.84 | -0.81 | -0.79 |

With the warm start the lead hardly matters: 3 s already gives nearly the same step, 10 s is as good as 20 s;
one clip (sequence_2_11 clip 5) comes closer to the full run only with 40 s (-1.22 against -1.40). 10 s is kept:
it costs a quarter of the run time, 40 s would cost more than half. With the cold start the frame-by-frame
comparison of the first trial showed the run joining the full run after about 10 s (tilt 0.04 deg, gyroscope bias
within 1.5e-4 rad/s at 10 s), when it does not run away.

**Time.** [measured] 328 s for the 28 runs with 2 jobs x 2 threads on the shared machine (load 16-25), 230-340 s
with `JOBS=4 THR=1` (results do not depend on the thread count); the tracks are made once (8 min, 16 s per clip).
The full-length runs of the same seven recordings are 74 000 frames, 30-40 minutes on 4 threads.

**How to run it on a change.**

    tools/turntest.sh mytag BIN=/path/to/new/srif                      # a changed estimator
    tools/turntest.sh mytag TRKS=x TRACKER=/path/to/new/srif-track     # a changed tracker (new tracks under ...yw<id>x*)
    tools/turntest.sh mytag TRKS=x TRKOPT="--step 1"                   # other tracker options
    python3 out/jobs/yw_tt.py ref,mytag --quiet                        # the two side by side, clip-by-clip differences
    python3 out/jobs/yw_md.py tt ref,mytag                             # the same as a table on the common clips

For the two parallel pieces of work: (a) a changed inertial sampling or integration lives either in the tracks
(the IMU segments are written by the tracker: `TRKS=<suffix> TRACKER=<binary>`) or in the estimator (`BIN=`); the
test is sensitive to 1 ms of camera-IMU timing (section 5), and `out/jobs/yw_tshift.py <ms> <suffix>` makes tracks
with the inertial samples moved in time for comparison. (b) exposure and gain in the front end: `BIN=` and the
switches; the clips of sequence_4_11 are the night ones (14 ms exposure), the other six recordings are in daylight
at 0.02-0.4 ms. In both cases compare on the common clips and against the three rounding samples
(`ref`, `refR`, `refS`).

## 5. What moves the turn test and what does not

One configuration at a time on the 28 clips (24 for the oracle rows: sequence_3_18 has no batch calibration). "Mean
abs err" is on the clips that ran in both that configuration and the reference configuration, whose value on the same
clips is in the next column. Scatter of the summary number between rounding samples: 0.003 deg; a clip changes by at
most 0.06 deg between them. [measured; `yw_md.py tt`, tables `out/jobs/yw_tt_<tag>.txt`, runs `out/srif/*_YW<tag>_c*`]

| configuration | clips run / failed | mean abs err (deg) | reference config. on the same clips | change | per turn A | per turn B | largest change on a clip |
|---|---|---|---|---|---|---|---|
| ref | 28 / 0 | 0.506 | 0.506 | +0.000 | +0.46 +- 0.09 | -0.21 +- 0.06 | 0.00 |
| refR | 28 / 0 | 0.504 | 0.506 | -0.002 | +0.45 +- 0.09 | -0.22 +- 0.06 | 0.06 |
| refS | 28 / 0 | 0.502 | 0.506 | -0.005 | +0.45 +- 0.09 | -0.22 +- 0.06 | 0.06 |
| og | 24 / 0 | 0.335 | 0.438 | -0.103 | +0.26 +- 0.09 | -0.15 +- 0.05 | 0.46 |
| oga | 24 / 0 | 0.340 | 0.438 | -0.098 | +0.27 +- 0.10 | -0.15 +- 0.05 | 0.51 |
| ok | 24 / 0 | 0.275 | 0.438 | -0.163 | +0.28 +- 0.07 | -0.08 +- 0.02 | 0.61 |
| oik | 24 / 0 | 0.194 | 0.438 | -0.244 | +0.14 +- 0.07 | -0.02 +- 0.01 | 0.65 |
| ot | 24 / 0 | 0.353 | 0.438 | -0.085 | +0.29 +- 0.10 | -0.16 +- 0.05 | 0.44 |
| oikt | 23 / 1 | 0.287 | 0.423 | -0.136 | +0.28 +- 0.09 | -0.08 +- 0.02 | 0.52 |
| f | 26 / 2 | 0.258 | 0.479 | -0.222 | +0.22 +- 0.06 | -0.03 +- 0.03 | 1.10 |
| g | 28 / 0 | 0.514 | 0.506 | +0.007 | +0.47 +- 0.11 | -0.19 +- 0.06 | 0.57 |
| fg | 27 / 1 | 0.225 | 0.496 | -0.272 | +0.13 +- 0.06 | +0.08 +- 0.03 | 0.89 |
| t | 28 / 0 | 0.533 | 0.506 | +0.026 | +0.49 +- 0.10 | -0.23 +- 0.06 | 0.29 |
| tp1 | 27 / 1 | 0.438 | 0.509 | -0.071 | +0.41 +- 0.08 | -0.17 +- 0.06 | 0.32 |
| tm1 | 27 / 1 | 0.527 | 0.496 | +0.031 | +0.48 +- 0.10 | -0.25 +- 0.06 | 0.25 |
| fej0 | 28 / 0 | 0.502 | 0.506 | -0.005 | +0.46 +- 0.08 | -0.22 +- 0.06 | 0.06 |
| fejoc | 28 / 0 | 0.506 | 0.506 | -0.001 | +0.46 +- 0.09 | -0.22 +- 0.06 | 0.06 |
| it3 | 28 / 0 | 0.503 | 0.506 | -0.004 | +0.45 +- 0.09 | -0.22 +- 0.06 | 0.09 |
| lat0 | 28 / 0 | 0.616 | 0.506 | +0.109 | +0.53 +- 0.12 | -0.27 +- 0.06 | 1.36 |
| lat60 | 28 / 0 | 0.495 | 0.506 | -0.011 | +0.45 +- 0.09 | -0.22 +- 0.06 | 0.08 |
| kf7 | 28 / 0 | 0.527 | 0.506 | +0.021 | +0.47 +- 0.09 | -0.23 +- 0.06 | 0.21 |
| ph0 | 28 / 0 | 0.634 | 0.506 | +0.128 | +0.43 +- 0.15 | -0.51 +- 0.11 | 1.88 |
| ph2 | 27 / 1 | 0.482 | 0.490 | -0.008 | +0.44 +- 0.09 | -0.20 +- 0.06 | 0.08 |
| one | 27 / 1 | 0.530 | 0.496 | +0.033 | +0.40 +- 0.09 | -0.42 +- 0.06 | 0.98 |
| nost | 26 / 2 | 0.622 | 0.502 | +0.119 | +0.57 +- 0.12 | -0.36 +- 0.05 | 0.77 |
| h | 28 / 0 | 0.535 | 0.506 | +0.029 | +0.49 +- 0.10 | -0.22 +- 0.06 | 0.45 |
| ng3 | 28 / 0 | 0.574 | 0.506 | +0.067 | +0.52 +- 0.12 | -0.22 +- 0.06 | 0.74 |
| sp15 | 26 / 2 | 0.569 | 0.520 | +0.048 | +0.58 +- 0.12 | -0.24 +- 0.06 | 1.33 |

Rows: `refR`, `refS` rounding samples (`ROWCHUNKS=0`, `SIMD=0`). `og`, `ok`, `oik`, `oga`, `ot` = **oracle
calibration**: the clip tracks with the batch system's calibration of that recording (time mean over the recording)
applied beforehand (`yw_oracle.py`, the conversion of `tools/oracle_inputs.py`): `og` gyroscope matrix, `oga` gyroscope
and accelerometer matrices, `ok` camera intrinsics (tracks re-derived, front end with `aria_cal_batch.txt`), `oik`
all three, `ot` = `oga` plus the batch time offsets. `f`, `g`, `fg`, `t`: calibration states (`CAL=r0t0r1t1` + `i0i1
CALINT=f`, `gm`, both, `tdta`), starting at the factory values in every clip. `tp1`, `tm1`: the inertial samples
moved by +1 / -1 ms against the images (`yw_tshift.py`). `oikt`: `oik` with the time-offset states. `h`: tracks at
20 Hz (`--step 1`). `fej0` `FEJ=0 RELIN=2`; `fejoc` `FEJOC=1`; `it3` `ITERS=3`; `lat0` `LAT=0`; `lat60` `LAT=60`;
`kf7` `NKF=7 LAT=0`; `ph0` `PHOTO=0`; `ph2` `PHOTO=2`; `one` `ONECAM=1 PHCAMS=1 PHSTEREO=0 PHXFOLLOW=0 CAL=r0`;
`nost` `PHSTEREO=0 PHXFOLLOW=0`; `ng3` `NG=3` (gyroscope noise x 3); `sp15` `SIGPX=.15`. "Failed" = the run ended
with a speed above 6 m/s somewhere (ran away) and is left out of that row; the per-turn columns are over the clips
that ran. The exact command of every row is in `out/jobs/yw_q1.list` .. `yw_q5.list`.

### 5.1 Calibration: most of it, and all of it on glasses B

- [measured] With the batch calibration applied (`oik`) the mean |error| of the 24 clips falls from 0.438 to
  **0.194 deg**; the gyroscope matrix alone gives 0.335, the intrinsics alone 0.275. Glasses B (8 clips): from
  0.30 to **0.03 deg** (errors 0.01-0.07 deg, per turn -0.02 +- 0.01): nothing is left; the intrinsics do most of
  it there (per turn -0.21 -> -0.08), the gyroscope the rest. Glasses A (16 clips): 0.51 -> 0.28 deg, per turn +0.39
  -> +0.14 +- 0.07. On sequence_4_11 (night) the gyroscope matrix is what acts (errors -0.64, +0.78, +0.86 ->
  -0.26, +0.43, +0.40; intrinsics: -0.64, +0.56, +0.80; both: -0.20, +0.19, +0.30); on sequence_2_11 (40 C) the intrinsics
  (-0.94, -1.40 -> -0.34, -0.78; gyroscope matrix: no change); on R_12 neither does much (-0.63, -0.44, -0.84 ->
  -0.49, -0.37, -0.53 with both).
- [measured] The states reach most of that inside a 40 s clip, from factory values: focal lengths 0.258 deg (0.479
  for the reference configuration on the same 26 clips), focal lengths and gyroscope matrix 0.225 (0.496 on the same
  27). But 2 and 1 of the 28 clips run away with them (sequence_2_11 clip 0, sequence_4_11 clip 3), none without:
  the states make the start fragile, as on the full recordings (`cs_status.txt`).
- **Who sets the heading through a turn** [measured, `yw_auth.py`, `yw_auth.log`]. For every clip the change of
  the error when the gyroscope matrix (or the intrinsics) is corrected, divided by the change expected if the
  estimate followed that sensor alone: the gyroscope's share is 0.18 in the median (quartiles 0.14-0.36), 0.45-0.62
  in the three S clips of the night recording, 0.06-0.29 in the S clips of glasses B; the cameras' share (focal
  length) is 0.61-0.75 in four daylight clips (sequence_1_20 clips 0 and 4, 1_19 clip 5, 2_11 clip 0; median 0.68
  for the clips with the head mostly level, 0.19 for the others). **In the N clips both shares are below 0.1**
  (gyroscope 0.07, focal length 0.09 in the median):
  there the heading change depends on neither scale. [reading] With the head down the rotation about the vertical
  is mostly a rotation about the viewing directions of the cameras, which the images measure without the focal
  length; with the head level it is a pan, which the images measure times the focal-length error, and what they do
  not hold comes from the gyroscope times its scale error. That is why the same rotation gives a step in one clip
  and none in another, why the focal states help in daylight and the gyroscope matrix at night (short photometric
  tracks, `drift_analysis.md`: the gyroscope carries more there), and why the turn term on glasses B sits in the
  fastest turns (section 3.1).
- [measured] More weight on the images does not help: gyroscope noise x 3 (`ng3`) 0.574 deg, pixel sigma halved
  (`sp15`) 0.569 deg with two clips running away, against 0.506. Corner tracks without the photometric points
  (`ph0`): 0.634 deg, and the turn term of glasses B goes from -0.21 to -0.51 +- 0.11 deg per turn, i.e. to what
  the gyroscope scale predicts (-0.48, -0.58): the photometric points are what holds the heading against the
  gyroscope in those turns.

### 5.2 Timing: 1 ms moves a clip by 0.1-0.3 deg

- [measured] Inertial samples 1 ms later (`tp1`): mean |error| 0.438 deg against 0.509 on the same 27 clips; 1 ms
  earlier (`tm1`): 0.527 against 0.496. Clip by clip the error moves by 0.14 deg rms (+1 ms) and 0.09 deg rms
  (-1 ms), up to 0.32 deg; R_12 clips 0 and 5: -0.63, -0.84 -> -0.34, -0.52 with +1 ms and -0.87, -0.86 with
  -1 ms. One clip runs away with each shift (R_12 clip 2; sequence_4_11 clip 3).
- [measured] The batch system's own time offsets (`ot` against `oga`: gyroscope -0.3 to +0.4 ms against factory,
  plus the half sample period of its reading of the samples) change clips by 0.08 deg rms, up to 0.27 deg, and do not
  improve the mean (0.353 against 0.340).
- [measured] The time-offset states (`t`: `CAL=r0t0r1t1tdta`) do not help either: 0.533 deg against 0.506, and on
  the oracle tracks (`oikt`) 0.287 against 0.195 on the same 23 clips (one runs away). But the value the state
  `td` reaches at the end of a 41 s clip is telling: **-0.2 to +0.1 ms on the night recording, 0.0 to +0.3 ms on
  glasses B, and 0.0 to +1.7 ms on the daylight clips of glasses A, above 0.7 ms in nine of the sixteen** (R_12:
  1.12, 0.21, 0.39, 0.77; R_11: 0.72, 0.22, 0.54, 1.64; 2_11: 0.26, 0.04, 1.43, 1.50; 3_18: 0.03, 1.14, 1.45, 1.21;
  its own sigma 0.02 ms), larger in the S clips than in the N clips of the same recording, and **on those daylight
  clips the same within 0.06 ms with the factory and with the batch calibration** (R_12: 1.12, 0.20, 0.37, 0.79;
  R_11: 0.71, 0.22, 0.52, 1.66; 2_11 clips 1 and 4: 0.10, 1.44), so it is not the
  calibration error taken for a time offset. The batch system's per-window gyroscope time offset has the same
  split: 1.2-1.5 ms peak to peak over R_11, R_12 and 2_11, 0.3-0.4 ms over 4_11, 1_19 and 1_20 (`yw_oracle.log`).
  [reading] Something in the daylight data of glasses A looks like the images being up to 1.5 ms late against the
  gyroscope, by an amount that changes within a recording; it is not the exposure time (0.02-0.4 ms there, 14 ms
  at night where the state stays at zero). Whatever it is, following it with `td` (or applying the batch offsets, or
  shifting by -1 ms, which are all the same direction) makes the heading change worse, and the opposite shift
  makes it better: so it is probably not a time offset but an error that resembles one (anything proportional to
  the image motion per frame does: 1 % of the displacement between two frames at 10 Hz is 1 ms). Not resolved;
  it is the most specific lead of this work for the timing and front-end work.
- [reading] A time offset between the cameras and the gyroscope gives an attitude error of (rate x offset) while the
  head turns, 0.25 deg at 250 deg/s and 1 ms; it would vanish when the head stops if the heading were anchored. It
  is not: in a fast turn every point leaves the images within a second, and what the estimate believes at the
  moment the last old point leaves is kept. So an error that is transient in principle becomes a heading step. This
  holds for anything that makes images and gyroscope disagree for a moment at a high rate; the test is the right
  judge for sample timing and exposure-time work, with the caveat that the direction that helps here (+1 ms) is
  not the one the batch offsets point to, so I do not claim a time offset is present, only that the clips are
  sensitive to one.

### 5.3 The estimator's linearization and structure: nothing to gain, latents needed

- [measured] Current Jacobians instead of first-estimate ones (`fej0`: `FEJ=0 RELIN=2`): 0.502 deg against 0.506,
  per turn unchanged, largest change of a clip 0.06 deg: the same as a rounding sample. Three iterations per solve
  (`it3`): 0.503, largest change 0.09 deg.
- [measured] The yaw leak of the inertial rows exists and does not matter. `GAUGE=1` on ten clips (tag `gauge`):
  the inertial factors that become rows have, along the rotation about gravity taken at the linearization points,
  0.2 to 3.8 % of their sensitivity to the attitude (0.006 to 0.07 % at the current estimates; the observation rows
  3e-11), and the block ends a 41 s clip holding 1300 to 4100 per rad of heading information (a sigma of 0.014 to
  0.045 deg). With the inertial rows projected (`fejoc`: `FEJOC=1`, the switch of the lifted-point work, present in
  this binary) the test gives 0.506 deg against 0.506, largest change of a clip 0.06 deg.
- [measured] Without latents (`lat0`: `LAT=0`, one keyframe) it is worse: 0.616 deg, and the clips that get worse
  are the ones with the fast head motions (sequence_2_11 clip 4: -0.56 -> -1.92; R_12 clip 0: -0.63 -> -1.07;
  sequence_2_11 clip 5 unchanged at -1.4 to -1.5). Seven keyframes without
  latents (`kf7`: `NKF=7 LAT=0`): 0.527 deg, clips within 0.21 deg of the reference configuration. Sixty latents
  instead of thirty (`lat60`): 0.495 deg, no clip changes by more than 0.08 deg, the clips with the fast head
  motions not at all: 30 latents are enough.
- [reading] Together with the reproduction result of section 4 (a clip started from scratch, without the block
  and the latents the full run had accumulated, makes the same steps): the heading steps in turns are not made by
  the linearization points, by heading information leaking into the block, or by the amount of iteration. What
  the estimator keeps from the frames it has dropped does matter in the fast head motions (less of it: larger
  steps), which fits the picture of section 5.2: the step is what remains when everything seen before the motion
  has left the window.

### 5.4 Front end and image rate: the photometric points and their stereo share carry the heading; no variant gains

- [measured] Corner tracks only (`ph0`): 0.634 deg (+0.13), glasses B -0.51 deg per turn (section 5.1).
  Photometric points only (`ph2`: `PHOTO=2`): 0.482 deg against 0.490 on the same 27 clips, no clip changes by more
  than 0.08 deg (one runs away at its start): the corner tracks add nothing to the heading in turns.
- [measured] Photometric points without their match and follow-up in the other camera (`nost`: `PHSTEREO=0
  PHXFOLLOW=0`; in the reference configuration 23 % of the points have a stereo match at creation and 27 % later):
  0.622 deg against 0.502 on the same 26 clips, per turn +0.57 (A) and -0.36 (B), two clips run away. One camera
  (`one`: left camera only, `CAL=r0`): 0.530 deg against 0.496 on the same 27 clips (one runs away); glasses B
  -0.42 +- 0.06 deg per turn against -0.21.
- [measured] Tracks at 20 Hz instead of 10 (`h`: `--step 1`; the estimator takes them as they are, 28 of 28 run,
  84 ms per frame on one thread): 0.535 deg against 0.506, per turn +0.49 / -0.22: no gain; single clips move by up
  to 0.45 deg.
- [reading] None of the front-end variants reduces the error. Taking information away (no photometric points, no
  stereo share, one camera) moves the heading towards what the gyroscope with its factory scale gives and makes
  starts fragile; adding weight or frames does not move it towards the truth, because with factory intrinsics the
  images are not a better rotation sensor than the gyroscope (section 5.1).

### 5.5 What is left when the calibration is right

- [measured] After the oracle calibration the errors above 0.3 deg are in R_12 (-0.49, -0.37, -0.53) and
  sequence_2_11 (-0.34, -0.45, -0.75); the three S clips of 4_11 keep 0.19-0.30 deg in the sense of the turn (about
  +0.15 deg per turn), R_11 and glasses B are at 0.01-0.18 deg. In R_12 clip 2 the whole error is one step of
  -0.5 deg within 2 s, at a head motion that goes from -130 to +240 deg/s (net -57 deg in the window); the step
  is the same in all four calibration
  variants. In R_12 clip 0 and sequence_2_11 clip 4 the steps sit at yaw-rate peaks of 200-300 deg/s as well.
  Exposure there is at its minimum (0.019 ms,
  gain 1: full sun; `yw_expo.py`), so exposure time is not what shifts the images.
- [measured] Over whole recordings these fast head motions are not the main part of the heading steps that the
  turn term leaves (section 3, item 3).
- **A steady heading rate appears once the turn term is gone.** [measured, `yw_winrate.py`, `yw_winrate.log`: all
  30 s windows of the full-length runs, fit `error = rate + k x turn`]

  | recording | reference configuration: rate (deg/min), k (deg/turn) | focal states (`Kf`): rate, k | focal + gyroscope (`Kfg`): rate, k |
  |---|---|---|---|
  | sequence_2_11 (A, 40 C) | -0.08 +- 0.07, +0.32 | -0.16 +- 0.06, +0.06 | -0.15 +- 0.06, +0.07 |
  | R_12_10cp (A) | -0.14 +- 0.05, +0.32 | -0.10 +- 0.05, +0.24 | -0.11 +- 0.04, +0.15 |
  | R_11_5cp (A) | -0.03 +- 0.07, +0.15 | -0.02 +- 0.08, +0.17 | -0.04 +- 0.06, +0.11 |
  | sequence_4_11 (A, night) | +0.13 +- 0.07, +0.24 | +0.12 +- 0.07, +0.26 | +0.16 +- 0.06, +0.03 |
  | sequence_1_19 (B) | +0.09 +- 0.05, -0.19 | +0.02 +- 0.03, -0.04 | +0.01 +- 0.03, +0.05 |
  | sequence_1_20 (B) | +0.07 +- 0.05, -0.11 | +0.03 +- 0.04, -0.01 | +0.05 +- 0.03, +0.09 |

  (Reference: the batch result. The other daylight recordings of glasses A with a large turn term, 2_12, 3_17 and
  3_18, are not in this table.) With the states on, sequence_2_11 turns steadily at -0.15 to
  -0.16 deg/min whatever the sense of the turns; against the pseudo ground truth, on sequence_2_12 the steps of ten of thirteen consecutive two-minute pieces
  are negative with `Kf` (-0.16, -0.49, -0.66, -0.49, -0.12, +0.09, -1.02, -0.67, -0.63, ...) for net turns of
  -166, +704, +41, +541, +545, +1067, -371, -648, -319 deg, and the run ends at -5.1 deg against the pseudo ground
  truth where the reference configuration ends at +0.5 (`cs_head.py`, `yw_events.py sequence_2_12 120 E2,Kf,Kfg`).
  [reading] This is why the focal states lose on sequence_2_12 (44 -> 34 points) although they remove the turn
  term: in the reference configuration the turn term (+0.35 deg per turn, net turns positive in the first half)
  happened to cancel a rate that was already there. On 3_17 and 3_18 the net turns are of one sign
  and a rate cannot be told from a remaining turn term (the y-axis part of the turn term in section 3.1 is the same
  quantity); on 2_12 and in the second half of 2_11 it can, and it is a rate.
- [reading] I do not know what the rate is. It has the size of the vertical Earth rate (0.18 deg/min); it is negative in the hot daylight recordings of glasses A, positive at night,
  near zero on glasses B. Things that give a rate rather than a turn term, none of them tested here: a gyroscope
  bias estimate that lags a bias moving with temperature; scale or axis errors of the gyroscope rectified by the
  periodic head motion of the gait (roll and pitch in quadrature make a net rotation about the third axis, and a
  1e-3 error of one of them leaves 1e-3 of it: with +-3 deg at 2 Hz in exact quadrature the net rotation is 1 deg/s,
  so at most 0.06 deg/min per 1e-3); the Earth rate re-projected when the head goes down while the bias holds its old body-frame
  value (at most -0.09 deg/min while the head is down 60 deg). The turn test does not measure it (30 s windows chosen
  for their rotation); section 7 says how a test for it would look.

## 6. What the heading error in turns is made of

As far as the measurements go; shares are of the turn test's mean |error| above the reference floor of about
0.05 deg unless said otherwise.

| part | size | evidence |
|---|---|---|
| **Rotation-scale calibration**: focal lengths and gyroscope scales away from factory, by amounts that change with temperature | glasses B: all of it (0.30 -> 0.03 deg). Glasses A: about half of the clip error (0.51 -> 0.28 deg), and most of the turn term of the full-length runs on the recordings with a batch result (section 3.1). All 24 clips: 0.438 -> 0.194 deg, i.e. 63 % of what is above the floor, 75 % of the squared error | [measured] oracle runs `og`, `ok`, `oik`; states `f`, `fg`; `yw_win.py`; batch calibration against temperature |
| **Estimator linearization** (first-estimate Jacobians, heading information leaking into the block through the inertial rows, number of iterations) | nothing: the rows `fej0`, `fejoc`, `it3` are within the rounding scatter (0.502-0.506 against 0.506, no clip moves by more than 0.09 deg), and a 41 s clip started from scratch reproduces the steps of the full run (rms difference 0.10 deg). The structure (latents, keyframes) offers no gain either; without latents the steps at fast head motions grow | [measured] section 4, section 5.3 |
| **Front end / timing in fast head motions**: steps of 0.3-0.5 deg at yaw-rate peaks of 200-300 deg/s that no calibration variant changes; sensitivity of 0.1-0.3 deg per clip to 1 ms | part of the 0.19 deg that the oracle leaves (R_12, 2_11: 6 clips of 0.34-0.75 deg); over whole recordings a minor part of the step variance that is not the turn term | [measured] section 5.5, `tp1`, `tm1`, `yw_whip.py`; cause [not determined] |
| **A steady rate**, negative on the daylight recordings of glasses A (+0.13 at night), visible once the turn term is removed | several degrees in 20-30 min: larger than what is left of the turn term with the states on; not measured by the turn test | [measured] `yw_winrate.py`; cause [not determined] |
| Unexplained in the turn test after the oracle calibration | 0.19 deg mean (0.28 on glasses A) | |

## 7. What to fix first, and how to use the test

1. **Calibration states that follow the temperature, on from the first second, without making the start fragile.**
   [reading] This is the first item on every count: it is the whole error on glasses B, half of the clip error on
   glasses A, and the term that makes sequence_3_17 / 3_18 / 2_11 the worst recordings (-33, -26, -11 net turns).
   What exists (focal lengths and gyroscope matrix as states) already brings the turn test from 0.51 to 0.23-0.26 deg
   and lowers the turn term of the full-length runs; what is missing: (a) the start: 1-2 of
   28 clips run away with the states (none without), `CALHOLD` only postpones them, and the first minute is where
   the calibration is farthest from its settled value (gyroscope scale 0.7-1.0e-3 off); a prior taken from the
   temperature (the device logs it; the batch tables give gyroscope scale and focal length against it for six
   recordings) would start the states near the truth instead of at the factory values; (b) the remaining +0.14 deg
   per turn on glasses A with the oracle. Judge: `tools/turntest.sh` (mean |error|, the
   per-turn numbers of both glasses, and the count of clips that run away); target 0.19 deg (oracle).
2. **The steady rate that the states uncover** (negative in daylight on glasses A). [reading] With the
   turn term gone this is what decides the long recordings (sequence_2_12: -5 deg), and it is why the states lose
   points on some recordings. It needs its own short test, which this work did not build: the same machinery
   (`turntest.sh CLIPS=<list>`, any window length) on windows chosen for *no* net rotation; but the random part of a
   60 s window is 0.2-0.3 deg (the fourteen such windows of `out/jobs/yw_clips_walk.txt`, chosen by
   `yw_selwalk.py` and not run), so resolving 0.2 deg/min to 0.05
   needs some 30-40 windows of 60 s, about 15 minutes per configuration. Until then the judge is `yw_winrate.py` on
   full-length runs (the constant of `error = rate + k x turn` over all 30 s windows).
3. **Fast head motions** (steps at 200-300 deg/s; 1 ms matters). [reading] Third, and shared with the two parallel
   pieces of work (sample timing, exposure): the clips R_12 0 / 2 / 5 and sequence_2_11 4 / 5 are the ones to watch
   (`ONLY="R_12_10cp|sequence_2_11"` runs them in a minute), with the oracle tracks (`TRKS=ik PHCALB=1`) so that
   calibration is out of the picture.

How to use the turn test from now on [reading]:
- It answers one question in five minutes: does a change alter the heading change across turn-arounds. A change of
  the mean |error| by 0.01 deg is outside the rounding scatter; the clips are selected on the reference
  configuration's own error, so compare configurations, do not quote the number as an accuracy.
- Always report three numbers: mean |error|, per-turn error of each pair of glasses, clips that ran away. The last
  one caught every fragile configuration here (states, `SIGPX=.15`, time shifts) that the mean alone would have
  flattered or hidden.
- For anything that is not calibration, run it on the oracle tracks too (`TRKS=ik PHCALB=1`, 24 clips, reference
  value 0.194 deg): otherwise the calibration error (0.25 deg of the 0.44) hides the effect.
- It does not see the steady rate (item 2), the scale, or anything that needs minutes of history; a gain on it must
  still be confirmed on the full-length runs, where `yw_win.py` / `yw_winrate.py <tags>` give the turn term and the
  rate from the stored trajectories in a minute.
- To add clips: `yw_select.py <seq> <length>` lists windows, a line in a clip list names one (`seq id track_t0 dur
  ta tb kind lead`), `yw_clipref.py <lists>` and `yw_warm.py --table <lists>` refresh the two caches (the second
  needs the full-length `E2` trajectory of the recording).

## 8. Diagnostics that do not exist in the estimator (described, not built)

1. **Rotation innovation log.** Per frame, after the solve: `r = Log(dR_gyro^T R_k^T R_k+1)` (3 numbers, body frame
   of frame k; `dR_gyro` the bias-corrected gyroscope rotation of the interval as the inertial factor integrates
   it), next to the integrated rotation vector `phi` of the interval and the rates `w_k`, `w_k+1` at its ends; one
   line per frame in the `STATELOG`. Regressed over a sliding minute, `r ~ A phi + td (w_k+1 - w_k)` gives a 3 x 3
   matrix A = (share of the images) x (gyroscope scale and axis error minus the cameras' angular scale error) and an
   apparent time offset `td`, separated because one follows the rotation and the other the angular acceleration.
   It would show, without any reference and without closing a loop through a state, when and about which axis the
   two sensors disagree, and whether the steps at head whips are a timing signature (r proportional to the change of
   rate) or not.
2. **Share of the gyroscope in the heading increment.** From the normal equations of a frame's solve: the
   derivative of (heading of the newest frame minus heading of the previous one) with respect to the rotation
   residual of the newest inertial factor about the vertical, a number between 0 and 1 (1: the gyroscope alone sets
   the increment; 0: the images alone), one per frame, with the `GAUGE` output. Section 5.1 measured it clip by clip
   by re-running with altered calibration (0.07 in the N clips, 0.5-0.6 in night turns); per frame it would say
   where a calibration error passes through and how that changes with a front-end change.
3. **Rotation from the images alone over a clip** (an offline tool on an observation log, not in the estimator):
   for consecutive frames the relative rotation from the bearings of both cameras with the translation free
   (epipolar constraint of the two-camera rig), chained over the window, its yaw against the reference; with
   factory and with batch intrinsics. It would measure the cameras' angular scale in pans directly and tell
   whether the images are biased in the fast head motions of section 5.5 or the fusion is.

## 9. What I could not determine

- The cause of the steady rate of section 5.5 (negative in daylight on glasses A, positive at night); whether it is
  there in the same size without the states or is partly made by them.
- The cause of the heading steps in fast head motions that the oracle calibration does not change (R_12, 2_11),
  and why +1 ms helps those clips while the batch time offsets do not. I did not look at the images of those
  instants, nor at the tracks' behaviour there.
- Why the oracle calibration leaves +0.14 +- 0.07 deg per turn on glasses A (the oracle is a time mean; the batch
  values move by 0.2-0.7e-3 within a recording, which is 0.07-0.25 deg per turn at particular times; not separated
  from the steady rate, which has the same sign as the net turns of those clips).
- sequence_3_18 has no batch calibration: its four clips have no oracle rows.
- The platform recordings R_06 / R_07 (+0.3 to +0.5 deg/min against their reference): not analysed.
- Indoor / outdoor, stairs and the behaviour at control points per recording: the paper's per-recording flags were
  not retrievable row by row; what is said in section 2 about the wearer at a tag comes from `drift_analysis.md`.
- The pseudo ground truth's own heading accuracy is not stated by the benchmark; its heading changes agree with the
  batch result to 0.09 deg rms over 30 s, and it was used here only for the full-length
  heading curves.
- The calibration-state rows of the turn test start every clip at the factory values; they measure how fast the
  states act, not what converged states give (for that: the full-length runs `Kf`, `Kfg` on the same windows).

## 10. Files

- `tools/turntest.sh`: the test. `out/jobs/yw_clips.txt` (28 clips), `yw_clips_lead.txt` (lead-time variants),
  `yw_clips_walk.txt` (14 windows without net rotation, not run), `yw_clipref.json` (reference side), `yw_init.txt`
  (start states).
- Scripts (`out/jobs/`): `yw_lib.py` (references in one convention, clip metric), `yw_t1.py`, `yw_rate.py`,
  `yw_fig1.py`, `yw_md.py` (recordings); `yw_events.py`, `yw_select.py`, `yw_select_all.sh`, `yw_mkclips.py`,
  `yw_selwalk.py`, `yw_sel60.sh` (windows and clips); `yw_clipref.py`, `yw_warm.py`, `yw_tt.py`, `yw_cmp.py`,
  `yw_refcmp.py`, `yw_fig2.py`, `yw_clipfig.py` (test and its checks); `yw_oracle.py`, `yw_tshift.py` (prepared
  tracks); `yw_win.py`, `yw_winrate.py`, `yw_whip.py`, `yw_gsc.py`, `yw_auth.py`, `yw_cov.py`, `yw_expo.py`
  (analysis); `yw_leadtab.py` (lead times); `yw_queue.sh`, `yw_q1.list` .. `yw_q5.list`, `yw_after.sh`,
  `yw_afterpid.sh`, `yw_mvtag.sh`, `yw_ev_all.sh` (plumbing: the lists hold every configuration as it was run; q2 and
  q3 were cut short and continued by q3 and q4); `yw_final.sh`, `yw_build.py`, `yw_fill.py`, `yw_rep_*.md` (tables
  and this report from its pieces).
- Logs: `yw_t1.log`, `yw_rate.log`, `yw_win.log`, `yw_winrate.log`, `yw_whip.log`, `yw_gsc.log`, `yw_auth.log`,
  `yw_refcmp.log`, `yw_ev_<seq>.log`, `yw_sel_<seq>.log`, `yw_oracle*.log`, `yw_queue.log`, `yw_tt_<tag>.txt` /
  `.json` (one per configuration), `yw_run_<tag>.out`.
- Tracks (`data/lamaria/`, all new names): `<seq>yw<id>{c0,c1,2,2ns}.txt` from the tracker, `<seq>yw<id>w2.txt`
  warm start, suffixes `g`, `ga`, `k`, `ik`, `t` (batch calibration applied), `tp1`, `tm1` (time shift), `h`
  (20 Hz), each with its `w` copy; `<seq>yw<id>L<lead>*` lead-time variants; `sequence_1_19ywT0*` the first trial.
- Run outputs: `out/srif/<seq>_YW<tag>_c<id>.{txt,log,sum,rpe,run}`; `YWcold` = cold start, `YWT0a/b` first trial.
