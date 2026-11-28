# The start of the estimator: a test, the cause of the runaways, a fix (2026-11-24)

Marks: **[M]** measured here (script and output named), **[R]** my reading of the measurements (not tested
separately). Paths are relative to the estimator directory unless they start with `srif/`. Scripts and intermediate
outputs: `out/jobs/st_*`; runs: `out/srif/*_ST*`; estimator copy: `srif/core_init` (binary `srif_init`, frozen
versions `out/jobs/st_bin/v0..v13`); status: `out/jobs/st_status.txt`.

**Follow-up of 2026-11-25: section 10** (what the start does when the alignment is not determined, `VIARULE=1`; crate
`srif/core_start`, scripts `out/jobs/st2_*`). It changes one statement of the sections below: the fallback "no
parallax -> start at rest" is replaced (sections 4 and 8).

**Follow-up of 2026-11-25 evening: section 11** (sequence_3_12 diverged with `VIARULE=1`: the end of the grace time
took a 6.85 m/s candidate with a 9.7 deg tilt change; `VIARULE=2` and the safety net `VIASN`; crate
`srif/core_start`, scripts `out/jobs/sx_*`).

## 1. Conclusions

In short. The present start runs away in 35 of 189 test starts, always when the wearer moves at the start, and for
one reason: the velocity is started at zero. An alignment of the first second of corner tracks with the inertial
samples, done before the first solve, gives the velocity (and the tilt) of the first frame; with a grace time of up
to 5 s for it to pass its own tests, 0 of 191 starts run away, the full-length scores of the training recordings
are unchanged within their spread, and sequence_1_10, which was lost, runs to the end. Recommended: `VIA=10 VIAT=5 VIAFIT=5` with
`srif_init` (v13); the trajectory then starts 1.0 s after the first frame (median; at most 4.5 s).

1. **Failure rate of the present start (reference configuration of `srif/run.sh`, `tools/starttest.sh ref`).** [M]
   35 of 189 starts run away within 20 s. All 35 are starts in the middle of a recording while the wearer moves:
   LaMAria stairs 9 of 30, turning 16 of 30, walking 9 of 30, TUM-VI walking 1 of 6. Standing starts 0 of 35; true
   starts of the recordings 0 of 46 (17 training recordings with the front end, 18 set 1 test recordings from their
   corner tracks, 11 TUM-VI). The two known true-start failures were added afterwards: both reproduce with the reference
   configuration (`x_ref`): sequence_1_10 with the front end (14 m/s within 20 s) and sequence_2_11 with `SIMD=0`
   (16 m/s). The same 35 run
   away with `ROWCHUNKS=0`: these failures are not a matter of rounding.
2. **Cause (one, for all 35): the start VALUE of the velocity, zero, while the wearer moves.** [M] On the 35 starts,
   with everything else unchanged (same priors): the true velocity as start value: 0 run away; the true attitude
   instead: 29; the true biases: 32; all three: 0. Widening the prior does not help (`VEL0=2`: 30; with
   `TILT0=.1`: 29); eight iterations per solve during the first 3 s: 16; both: 13; `PROB=0`: 34.
   Without the photometric front end (`PHOTO=0`): 6. [R] The mechanism: the front end looks for a point where the
   predicted state puts it and refuses what lies more than `PHMAXD` = 8 px from there, and it traces points
   without stereo depth along an epipolar curve computed from the predicted motion; with the velocity taken as
   zero at 1.4 m/s the prediction of a point 2 m away is 17 px off per frame, so the observations that survive are
   those that agree with standing still (far points). The gate of the estimator then removes 150-350 of the 700
   observations of every frame, and the first solves put what is left of the inconsistency where the priors are
   loosest relative to the truth: the biases (|ba| 0.6-1.4 m/s2 and |bg| up to 0.14 rad/s within 0.3 s, against a
   true size of 0.03 m/s2 and 0.001 rad/s). The accelerometer bias then stays, and the velocity error grows by
   1-1.5 m/s every second.
   sequence_1_10 is the same failure at a true start: the wearer already walks at about 0.25 m/s when the run starts
   (with 0.22 m/s as the start value and nothing else changed it runs, 3.3).
3. **The corner tracks alone do not make the start robust either.** [M] Corners only, all 191 starts: 10 run away
   with the reference priors, and no combination of the existing switches does better than 5 (wide velocity
   prior 15, with eight iterations 9, without the start gate 11; reference priors with eight iterations and no
   gate 5). With one camera per point and no stereo depth the first second is a monocular visual-inertial
   initialization, and the filter's first solves are not one.
4. **Fix: an alignment of the first frames before the first solve (`VIA=10`, new, `srif/core_init/src/start.rs`).**
   For the first 10 frames nothing is solved, nothing is gated and the photometric front end waits. At frame 10
   the velocity and the tilt of the first frame are found from the corner tracks and the inertial samples (five
   numbers: given them the inertial samples give every frame, and every track its best distance), the frames are
   set from them, and the filter goes on as before with the front end. When the tracks show no parallax the run
   starts at rest as before; when the fit is bad or the scale is not determined by the first second it tries once
   more with 16 frames. [M] On 110 mid-recording starts where it accepts a result: velocity error median 0.035
   m/s (90 % below 0.15), tilt error median 0.33 deg against 1.41 deg for the tracker's header. Cost: once, 1.0 s of one thread per attempt (median; 90 % below 1.4 s, on a
   loaded machine).
5. **Grace time (`VIAT=5`, added on the directive of 11:00): the start may wait up to 5 s for an alignment that
   passes its tests, and writes no pose before the filter starts.** When both attempts from a first frame are
   refused the run starts again 10 frames later (first frames at 0, 1, 2, 3 s; the last attempt ends at 4.5 s);
   only the last one accepts an undetermined scale or gives up. [M] Time from the first frame to the first pose
   over the 191 starts: median 1.0 s, 95 % within 2.5 s, largest 4.5 s (163 at 1.0 s, 6 at 1.5 s, 9 at 2.0 s, 5
   at 2.5 s, 4 at 3.0 s, 3 at 4.0 s, 1 at 4.5 s: that one gave up at the limit and started at rest).
6. **Failure rates** [M] (`tools/starttest.sh`; ran away / slow, of the starts run):

   | start | all | mid stairs | mid turning | mid walking | mid standing | TUM-VI mid | true starts |
   |---|---|---|---|---|---|---|---|
   | reference | 35 / 1 of 189 (+ 2 / 0 of the 2 known ones) | 9 / 0 of 30 | 16 / 0 of 30 | 9 / 1 of 30 | 0 / 0 of 30 | 1 / 0 of 23 | 0 / 0 of 46 |
   | `VIA=10` (v12) | 2 / 2 of 191 | 2 / 0 | 0 / 0 | 0 / 1 | 0 / 0 | 0 / 1 | 0 / 0 of 48 |
   | `VIA=10 VIAT=5` (v13) | 1 / 0 of 191 | 1 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 of 48 |
   | `VIA=10 VIAT=5 VIAFIT=5` (v13) | 0 / 0 of 191 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 of 48 |

   Errors with `VIAT` count from the first pose. The grace time fixes one of the two stairs runaways of the fixed
   window (M027) and two of its three slow starts (M094, M123). It does not fix M024 (stairs: an alignment with a
   fit of 5.1 sigma is accepted at the second first-frame and is 0.7 m/s off; with `VIAFIT=5` it is refused there, an alignment with a fit of
   3.8 is accepted at the third first-frame, and the start runs: row below). sequence_1_10 with the front end
   and sequence_2_11 with `SIMD=0` start with both. Rounding sample (`ROWCHUNKS=0`): 0 of the 191 verdicts change (1 ran away; `a13_viat5r`).
7. **Full-length runs lose nothing.** [M] One run per recording and variant (`out/jobs/st_full.sh`, tags `STn` = `VIA=10`, `STg` =
   `VIA=10 VIAT=5`; `out/jobs/st_fulltab.py`). Benchmark score, mean of the eleven training recordings with control
   points: 60.6 with either, reference `E2` 61.2; on the six recordings that have three reference samples: 65.7 /
   65.8 against 67.2, 65.6, 67.7. Error per 5 s window, R_01 .. R_07: 0.526 % / 0.511 % (reference samples 0.553,
   0.530, 0.544). TUM-VI room1 0.030 / 0.030 m (0.030), corridor1 0.204 / 0.205 (0.184-0.191), outdoors4 0.910 /
   0.911 (0.823-0.965). **sequence_1_10 runs to the end with both** (before: it ran away in both rounding
   samples). Nothing is lost within the spread of the reference samples (2-3 points per recording;
   sequence_4_10 alone ranges 73.5-83.1), and nothing is gained on the recordings that started before, which was
   not expected either.
8. **Scoring with a trajectory that starts late.** [M] Of the control points of the 11 training recordings, one
   (sequence_2_12) has detections in the first 5.3 s (21 of its 367), and none has all of them there.
   [R, from the source] The benchmark's triangulation skips a detection whose image has no
   pose (`lamaria/structs/control_point.py:202`); a control point without any posed detection would count with
   score 0. [M] (`out/jobs/st_late.sh`) The reference runs of sequence_2_12 and 1_19 with their first
   5 s removed score exactly what the complete ones do (43.5, 80.9); the pose recall counts the pseudo-ground-truth
   keyframes of the missing seconds as misses (R@1m 100 -> 99.5 on sequence_1_19, R@5m 98.3 -> 98.0 on 2_12);
   `srif-eval` gives the same ATE and window error. With `VIAT=5` the trajectories of the 22 full-length runs start
   1.0 s after the first frame on 18, 2.0 s on sequence_1_10, 2.5 s on sequence_1_19 and 2_12, 3.0 s on 3_18.
9. **A health check with restart is implemented (`RESTART`, `HC*`) but not recommended.** [M] With "six frames in a
   row with every step refused" as the sign: 7 restarts in 191 starts, one start saved, one good start lost.
10. **Recommended default: `VIA=10 VIAT=5 VIAFIT=5`**, everything else of `srif/run.sh` unchanged (the other
    defaults of the alignment: `VIAPAR=.03 VIASCALE=.2 VIAVEL0=2 VIATILT0=.05 VIASTEP=5 VIABASE=10`). [M] Start
    test: 0 run away of 191 (`a13_viat5f5`; reference 35 + 2 known); full length: as `VIAT=5`
    above ([M] no attempt of the 22 full-length runs has a fit above 3.5, so `VIAFIT=5` gives the same runs as the
    `STg` ones: read from their logs, not run again). The price: the trajectory starts 1.0 s after the first frame
    (median; 2.5 s for 5 % of the starts, 4.5 s at most), and a one-off 0.8-1.0 s of computing per attempt.
    If every frame must have a pose, `VIA=10` alone is the alternative (2 run away of 191; poses from the
    first frame on). `VIAFIT=5` rests on one start (section 9): with the default 6 the grace time has 1 run away.
    Not recommended: a wider velocity prior without the alignment, a later first frame, the stillness test
    (`STILL`), `VINIT`, `PHSTART`, `RESTART` (section 7); the exposure start time (section 6) is optional.
11. **The directive's point 2 (more than five numbers, a longer window).** Not built. [M] A window that grows to
    3.5 s with the five-number model is worse than new first frames (section 4). [R] Biases would be the next
    thing a longer window needs; with windows of 1.0-1.5 s they are below the noise of the corner tracks.
12. **Exposure transient (the coordinator's addition).** [M] The alignment alone covers sequence_2_11 (first 5 s
    window 9.30 deg with the reference start, 0.21 deg with the alignment at the same 0.3 s, 0.31 deg with the
    exposure start time): the 9.3 deg were the moving start. On R_07_medium (at rest at the start) the alignment
    has nothing to correct (1.87 -> 1.50 deg; 0.53 deg once the first second is not written) and the exposure
    start time brings 0.22 deg. No exposure rule was built into the estimator; it can be applied as the first
    frame of the run (section 6).

## 2. The start test

`tools/starttest.sh <tag> [ENV=val ...] [BIN=...]` (head of the script: usage). 191 starts, 20 s (200 frames) each
(23 s with `VIAT`); 10 minutes with 4 runs of one thread each for the whole list with the front end, 2 minutes with
corners only.

- **True starts (48):** the first 200 frames of 17 LaMAria training recordings (front end), of the 18 set 1
  test recordings (corner tracks only, `PHOTO=0`: their images are deleted), of 11 TUM-VI sequences, and the two
  known failures: sequence_1_10 with the front end (images restored for this work, see section 9) and
  sequence_2_11 with `SIMD=0`.
- **Mid-recording starts (143):** clips of 23 s cut with `srif-track <t0> --dur 23` (its own header: attitude
  from accelerometer and gyro over +-1 s, velocity zero, biases zero): 120 from the 18 LaMAria training
  recordings, 30 each of four kinds decided with the full-length reference run `E2` at the start instant
  (`out/jobs/st_mkclips.py`: standing = mean speed below 0.2 m/s over [-0.5, +1.5] s; stairs = mean vertical speed
  above 0.25 m/s; turning = heading change above 70 deg in 2 s; walking = speed above 0.7 m/s throughout, heading
  change below 30 deg), 23 of them on the second pair of glasses (sequence_1_19, 1_20); 23 from TUM-VI.
  List: `out/jobs/st_starts.txt`; tracks `data/lamaria/<seq>st<k>2.txt`, `data/tumvi_st/c<k>/`.
- **Verdicts (`out/jobs/st_eval.py`):** RUN = ran away (speed above 6 m/s, or the run stopped, or velocity error
  above 1 m/s after 10 s, or displacement error above 10 m); SLOW = not converged at the end (velocity error above
  0.15 m/s, tilt above 1 deg, or displacement error above 2 m); time to convergence (velocity error below 0.1 m/s
  and tilt below 0.5 deg from then on); errors at 1, 2, 3, 5, 10, 20 s. No global alignment: velocity is compared
  in the body frame, tilt as the angle between the verticals seen from the body, position as the displacement
  since the first pose in the current body frame. With `VIAT` all times count from the first pose written, and the
  time from the first frame of the tracks to it is reported.
- **References.** Mid starts: the full-length run `E2` (same body frame, its own velocity). True starts:
  `pgt.txt` (R_01 .. R_07), TUM-VI mocap, the pseudo ground truth `pgt_imu.txt` (R_11 .. R_13, sequence_4_10, 4_11),
  and our SLAM Dunk batch run for the others (sequence_1_19, 1_20, 2_11, 3_17, 3_18, the set 1 test recordings and the
  two known failures; its world is not gravity aligned, so its vertical is fitted against our full-length run). [M] (`out/jobs/st_refchk.py`) against the full-length runs after their
  first minute: the mocap agrees to 0.01-0.05 m/s but only 0.2-1.4 deg (no tilt reference on TUM-VI); `pgt_imu.txt` (keyframes every 0.2-1 s) to 2.2-2.5 deg and 0.1 m/s: used for the
  displacement only (R_11 .. R_13, sequence_4_10, 4_11 have no velocity or tilt reference at their true start).
  The reference of R_01 .. R_07 repeats one pose for its first 0.5 s: no truth there before 0.6 s.
- **Repeatability.** [M] The 35 runaways of the reference configuration are the same 35 with `ROWCHUNKS=0` and
  with the copy `srif_init` (`f_ref1`, `f_refr`). The start with the grace time and its rounding sample
  (`a13_viat5`, `a13_viat5r`): the same verdict on all 191 starts, the same times to the first pose (the alignment
  runs before anything `ROWCHUNKS` touches).

Reference configuration, by kind of start [M] (`out/jobs/st_res_ref.txt`; errors over the runs that did not run
away; "tconv": median time to convergence in s and how many never converged):

| kind of start | runs | ran away | slow | tconv | velocity error at 5 s: median / p90 (m/s) | tilt at 5 s: median / p90 (deg) |
|---|---|---|---|---|---|---|
| mid, stairs, LaMAria | 30 | 9 | 0 | 2.2 (2 never) | 0.01 / 0.05 | 0.18 / 0.77 |
| mid, turning, LaMAria | 30 | 16 | 0 | 2.0 | 0.02 / 0.03 | 0.07 / 0.24 |
| mid, walking, LaMAria | 30 | 9 | 1 | 2.6 (2) | 0.01 / 0.06 | 0.16 / 0.47 |
| mid, standing, LaMAria | 30 | 0 | 0 | 2.5 (1) | 0.01 / 0.03 | 0.12 / 0.59 |
| mid, TUM-VI (stairs, turning, walking, standing) | 23 | 1 | 0 | 1.4-12.5 | 0.00-0.01 / 0.01-0.02 | - |
| true start, LaMAria training | 17 | 0 | 0 | 2.4 | 0.02 / 0.03 | 0.17 / 0.88 |
| true start, set 1 test (corners only) | 18 | 0 | 0 | 2.2 | 0.02 / 0.06 | 0.11 / 0.22 |
| true start, TUM-VI | 11 | 0 | 0 | 0.2 | 0.01 / 0.02 | - |
| all | 189 | 35 | 1 | 2.3 (7) | 0.01 / 0.03 | 0.14 / 0.76 |
| glasses A / glasses B (LaMAria) | 117 / 38 | 22 / 12 | 1 / 0 | | | |

## 3. Diagnosis

### 3.1 What separates the 35 starts that run away [M]

`out/jobs/st_plan1.txt` and `st_plan13.txt` (logs `*.log`), list `out/jobs/st_starts_fail.txt`; number of the 35
that still run away:

| change | ran away |
|---|---|
| none (`f_ref1`); `ROWCHUNKS=0` | 35; 35 |
| start state of the full-length run: velocity, attitude, biases (`ORACLE=VB,Q,BA,BG`) | 0 |
| true velocity only (`INITVB`), tracker's attitude, zero biases | 0 |
| true attitude only (`INITQ`) | 29 (+1 slow) |
| true biases only | 32 |
| `VEL0=2`; `VEL0=2 TILT0=.1` | 30; 29 |
| `INITIT=8` (eight iterations per solve for 3 s); with `VEL0=2`; with `VEL0=2 TILT0=.1` | 16 (+1); 13; 13 |
| `PROB=0` | 34 |
| `PHOTO=0` (corners only); with the true velocity | 6; 0 |
| `BA0=.03 BG0=.002` (bias priors at their measured size) | 31 (+1) |
| `PHMAXD=40` (the front end accepts a point up to 40 px from its prediction) | 31 |
| `PHSTART=2` (corners alone for the first 2 s, then the front end) | 5 |
| `PHMONO=.3` (at most 30 % of the front end's points without stereo depth) | 25 |
| `PROBST=0` | 31 (+1) |
| `NINIT=10`; `NINIT=40`; `INITSTEP=0` | 32 (+2); 34 (+1); 34 (+1) |
| `GATE=10`; `HUBER=3`; `RHO0=.5` | 29 (+1); 34; 34 |
| `STILL=1` (zero-velocity prior only when the first 0.5 s are quiet, else 2 m/s and 0.05 rad) | 28 (+2) |
| `VINIT=3` (velocity from the points with stereo depth) | 28 (+1) |

### 3.2 The first solves of a start that runs away [M]

Start M003 (R_12_10cp, walking down stairs at 0.5-1.4 m/s; `out/jobs/st_one.sh M003 <tag>` with `STDIAG`):

- frame 0: 9 of 700 points have a stereo depth and enter the solve; 690 wait on probation (`PROB=3`);
- frame 1: velocity estimate 0.22 m/s (true 0.68), 23 observations gated;
- frame 2: the 356 points of frame 0 are admitted together with distances triangulated from three frames whose
  baseline is the estimated one (a third of the true one); the dense cost goes to 35, the inertial cost to 64, the
  first frame is 45 chi-square from its prior, the accelerometer bias jumps to 0.64 m/s2, 174 observations gated;
- frames 3-20: 140-320 observations gated per frame, tilt error from 3.0 to 8 deg, |ba| to 1.4 m/s2 and constant
  from 2 s on; the velocity error then grows by 1.4 m/s per second.

A moving start that survives (M001, M004) does it in the first two solves: the velocity estimate is at 0.9 of
1.3 m/s after frame 1, and it still loses 250-350 observations to the gate at frames 2 and 3.

The starts of the reference configuration, first second [M] (`out/jobs/st_health.py ref`): largest |ba| median
0.21 m/s2 (0.64 in the runs that run away), up to 1.7 m/s2 in runs that survive; largest |bg| median 0.013 rad/s,
up to 0.08; the true biases (full-length runs, 35 LaMAria recordings): mean per axis 0.026 m/s2 rms and 0.0009
rad/s rms, largest |ba| anywhere 0.11 m/s2, |bg| 0.005 rad/s. The start is violent also when it succeeds.


### 3.3 The quantities the question lists

- **Velocity prior against the true velocity.** [M] The moving mid starts have 0.4-2.1 m/s at the start; the prior
  is 0 +- 0.1. What matters is the value, not the width (3.1).
- **Tilt.** [M] (`out/jobs/st_still_05.txt`, 185 starts) error of the tracker's header: standing median 0.46 deg,
  90 % below 1.5; moving median 1.5 deg, 90 % below 4.4, largest 7.4 (turning: median 2.8). `TILT0` is 1.7 deg.
  The true attitude alone saves 6 of 35 (3.1). [R] The header averages the specific force over +-1 s: a speed
  change of 0.5 m/s inside that window is 1.5 deg.
- **Stillness from the inertial samples.** [M] (`out/jobs/st_still.py`) Of 60 starts below 0.15 m/s only 20 can be
  told still from the first 0.5 s (angular rate below 0.2 rad/s and accelerometer spread below 0.3 m/s2), with one
  false call at 0.22 m/s: a standing wearer moves the head. A stillness test can confirm a still start, it cannot
  be the default decision.
- **Share of points without stereo depth; depth of the first points.** [M] (`out/jobs/st_dref.py d_ref`: the 108 moving
  mid starts with the reference configuration and `STDIAG`) Of the 700 points of frame 0 (500 photometric, 200
  corners) the ones with a stereo depth, which are all the solve has for two frames: median 50 (7 %; 10 % to 90 %
  of the runs: 21 to 125) in the 35 runs that run away, 112 (16 %; 33 to 250) in the 73 others. At frame 2 a
  median of 458 / 515 points without stereo depth are admitted at once. Median inverse distance of the points in
  the solve at frame 0: 0.45 / 0.23 per metre (2.2 m / 4.3 m): the runs that run away have fewer stereo points and
  nearer ones. Observations gated at frames 1-3: 622 / 561: the surviving starts lose nearly as many.
- **Exposure transient.** [M] sequence_1_10 (`out/jobs/st_sat.py` on its images; it has no
  exposure data): share of saturated pixels 100 % at 0.0 s, 54-56 % at 0.2 s, 16-23 % at 0.3 s (the first frame of
  the run), 6-8 % from 0.5 s on: the run starts inside the transient. But the transient is not what makes it run
  away (`p_*` runs of `st_plan13.txt`, reference configuration, front end from the first frame unless said): with
  the velocity the alignment finds, 0.22 m/s, as start value (`INITV`): runs. Also runs: first frame at 1.3 s or
  2.3 s (`START=10`, `20`; the wearer is at 0.03-0.1 m/s around 1.2-1.4 s), front end from 1.5 s (`PHSTART`),
  `PROB=0`, `PHMONO=.3`. Still runs away: `VEL0=2`, `INITIT=8`, `PHMAXD=40`. [M] The training recordings whose
  exposure settles after 0.3 s (R_04 0.7 s, R_06 0.5, R_07 1.2, R_12 0.5, sequence_2_11 0.55, by
  `out/jobs/ex_t0.txt`) all start with the reference configuration (0 of 18). The two transient cases named by
  the exposure study are in section 6.
- **Start-up window (`NINIT`, `INITSTEP`), gate, Huber, `RHO0`, `PROBST`, `PHMONO`.** [M] On the 35 (table of 3.1):
  the length of the start-up window and the way it shrinks do not matter (32 to 34 still run away), nor do the
  Huber threshold and the first inverse distance (34); a gate at 10 instead of 3.5 saves 6, fewer points without
  stereo depth in the front end 10, the front end 2 s later 30. [R] Everything that helps keeps the photometric
  points out of the first solves or lets fewer of them in; nothing that only changes how the solve treats them
  helps much.

### 3.4 Corners only [M]

All 191 starts with `PHOTO=0` (`out/jobs/st_plan2.txt`): reference priors 10 run away (+3 slow); `VEL0=2` 15 (+5);
`VEL0=2 INITIT=8` 9 (+6); with `INITGATE=-1` 11 (+5); with `TILT0=.1` 13 (+6); with `NINIT=40` 14 (+7); with
`INITGATE=10` 8 (+4); with `PROB=0` 10 (+5); reference priors with `INITIT=8 INITGATE=-1` 5 (+4). With a wide
velocity prior, standing starts run away (4 of 30): [R] nothing but the tilt then holds the velocity (a tilt error
of 2.5 deg is 0.43 m/s per second) and points without parallax can be put at any distance.

## 4. The fix: alignment of the first frames (`VIA`)

`srif/core_init/src/start.rs`, `Brk::via`. While it is pending (`via_state == 0`) `add_frame` predicts the new
frame, stores its observations and returns: no solve, no gate, no photometric front end. At frame k (`VIA=k`, 10):

1. tracks with observations in three frames or more; the frames of the window are functions of the first frame's
   velocity v0 and of a tilt change of the header's attitude (two angles): every later frame is the inertial
   prediction of the one before (biases as the header's). For a given (v0, tilt) every track takes its best
   inverse distance (search, then Gauss-Newton); the cost is the Huber cost of the solve over all observations;
2. direction: the observations of frames 0-4, at rest and at 1 m/s in 26 directions, then Gauss-Newton on v0;
3. speed and tilt: all frames; candidates are 9 speeds along that direction (0 included) times 13 tilt changes (0,
   4 and 8 deg in 6 directions) on 60 tracks; then Gauss-Newton on the five numbers (numerical Jacobian of the
   residuals at their re-fitted distances, Huber weights fixed per iteration, priors of 2 m/s on the speed and 0.05
   rad on the tilt change) from the best candidate at rest and from the best of all; the one from rest is kept
   unless the other is better by 5 %;
4. tests: **parallax** (median over the tracks of inverse distance times camera displacement below 0.03 rad: no
   translation to speak of: the run starts at rest as without `VIA`, at once); **fit** (median track rms above `VIAFIT` = 6
   sigma: refused; 5 in the recommendation); **scale** (the speed put at 0.6 and 1.6 times its value, tilt optimized again: if the cost is
   not 20 % worse the window does not determine the scale: refused; if it is lower the minimization goes on from
   there). After a refusal it tries again 5 frames later, once;
5. accepted: the frames stay at the result, the points at their distances, the linearization point of the first
   frame's velocity (the centre of its prior) moves to v0.

Without `VIAT` (fixed window): at the second attempt an undetermined scale is accepted (there is parallax, so rest
is wrong for sure), a bad fit is given up (start at rest); `main` writes the trajectory lines of the frames before
the alignment again from the window after the first solve, so the trajectory has every frame.

With `VIAT=s` (grace time, `st_patch15.py`): after two refusals the run is started again from a first frame 10
frames later (`VIABASE`; a new header attitude from the inertial samples around it, a new alignment window), as
long as the last attempt from there ends within s seconds of the original first frame; the last of these starts
behaves as the fixed window does. No pose is written before the first solved frame and nothing is filled in
backwards. The window does not grow beyond 16 frames: [M] a window that
grows from the same first frame instead (bias-free model, attempts every 5 frames up to 36 frames, corners only,
`g_c`) does worse: of the 29 starts refused at 11 frames, 14 get the scale determined later, 7 are still
undetermined at 3.5 s, 4 are given up for the fit, 4 find no parallax (new first frames: 22, 0, 1, 6), and the fit
of the attempts grows with the window (mean 2.2 sigma at 11 frames, 3.6 at 16, 4.3 at 21, 5.3 at 26, 7.1 at 36:
the starts that get that far are the hard ones, but the model without biases is also stretched). Biases are not estimated in the alignment (the
directive's point 2): [R] over 1.5 s a gyro bias of 0.002 rad/s turns the last frame by 0.7 px and an
accelerometer bias of 0.03 m/s2 moves it by 3 cm, against a fit floor of the corner tracks of 3 sigma = 0.9 px; it
was not tried, because the window stays short.

What was needed to make the alignment work, in the order found [M]:

| version | change | corners only, 191 starts: ran away (+slow) | front end: ran away (+slow) |
|---|---|---|---|
| - | no alignment (reference) | 10 (+3) | 35 (+1) of 189 |
| v5 | residuals capped at 20 sigma; charts of the points fixed in the world | 10 (+10) | - |
| v7 | no cap (a wrong velocity must keep its gradient); the chart of a point turns with its host (else a tilt change of 3 deg costs 12 px on every point and the tilt does not move) | 9 (+5) | 2 of the 35 |
| v8 | priors on speed and tilt change, start from rest and from the best candidate | 6 (+7) | 9 (+2): 4 standing and 2 true starts NEW (1.5-4.7 m/s found with far points) |
| v9 | parallax test | 2 (+7) | 4 (+2) |
| v10 | tilt candidates (a header 10.8 deg off at the true start of R_02_easy was taken for 1.2-1.8 m/s) | 3 (+4) | 4 (+1) |
| v12 | scale test | 1 (+3) | 2 (+2) |
| v13 | grace time `VIAT=5` | - | 1 (+0) |
| v13 | grace time and `VIAFIT=5` | - | 0 (+0) |

Accuracy of the accepted alignments of the fixed window, mid starts [M] (`out/jobs/st_viachk_a12_via10.txt`;
truth: the full-length run at the first frame):

| kind | accepted | velocity error median / p90 / max (m/s) | tilt error median / p90 (deg) | header's tilt error median / p90 |
|---|---|---|---|---|
| standing | 5 of 35 (30: no parallax, start at rest) | 0.02 / 0.02 / 0.02 | 0.26 / 0.53 | 0.60 / 1.08 |
| walking | 36 of 36 | 0.05 / 0.32 / 0.85 | 0.28 / 1.16 | 0.79 / 1.97 |
| turning | 35 of 36 | 0.04 / 0.12 / 0.36 | 0.43 / 1.27 | 2.80 / 5.70 |
| stairs | 34 of 36 | 0.02 / 0.06 / 3.01 | 0.28 / 0.99 | 1.79 / 3.47 |

Outcomes of the alignment over the 191 starts [M] (`out/jobs/st_viaout.py`):

| outcome | fixed window (v12) | grace time (v13) |
|---|---|---|
| accepted at the first attempt | 117 | 117 |
| no parallax at the first attempt: start at rest | 46 | 46 |
| refused, then accepted with the scale determined (at the same or a later first frame) | 4 | 21 |
| refused, then no parallax: start at rest | 2 | 6 |
| refused twice, scale not determined, accepted all the same | 19 | 0 |
| given up (start at rest with parallax present) | 3 | 1 (at 4.5 s) |

At the true starts of the training recordings the wearer is often not at rest 0.3 s after the first image: the
alignment finds 0.40-0.80 m/s on sequence_1_19, 1_20, 2_11, 2_12, 3_18 and 4_10, and 0.22 m/s on sequence_1_10.
The reference start gets through sequence_1_20 with 450-500 observations gated per frame at frames 2 to 4.

By kind of start [M] (`out/jobs/st_res_a12_via10.txt`, `st_res_a13_viat5.txt`; fixed window / grace time):

| kind of start | runs | ran away | slow | tconv (s) | velocity error at 5 s: median / p90 (m/s) | tilt at 5 s: median / p90 (deg) |
|---|---|---|---|---|---|---|
| mid, stairs, LaMAria | 30 | 2 / 1 | 0 / 0 | 1.7 / 0.7 | 0.00 / 0.02; 0.00 / 0.03 | 0.07 / 0.54; 0.06 / 0.38 |
| mid, turning, LaMAria | 30 | 0 / 0 | 0 / 0 | 1.4 / 0.4 | 0.01 / 0.04; 0.01 / 0.03 | 0.05 / 0.24; 0.05 / 0.24 |
| mid, walking, LaMAria | 30 | 0 / 0 | 1 / 0 | 3.5 / 2.2 | 0.01 / 0.08; 0.01 / 0.06 | 0.20 / 0.80; 0.14 / 0.54 |
| mid, standing, LaMAria | 30 | 0 / 0 | 0 / 0 | 2.8 / 2.1 | 0.01 / 0.04; 0.01 / 0.03 | 0.12 / 0.45; 0.07 / 0.40 |
| mid, TUM-VI | 23 | 0 / 0 | 1 / 0 | 1.4-11.3 / 0.4-9.8 | 0.01 / 0.01-0.02 (both) | - |
| true start, LaMAria training | 17 | 0 / 0 | 0 / 0 | 2.2 / 1.4 | 0.02 / 0.03; 0.02 / 0.02 | 0.14 / 0.44; 0.15 / 0.23 |
| true start, set 1 test (corners only) | 18 | 0 / 0 | 0 / 0 | 2.7 / 1.6 | 0.02 / 0.06; 0.02 / 0.04 | 0.09 / 0.53; 0.10 / 0.19 |
| true start, TUM-VI | 11 | 0 / 0 | 0 / 0 | 0.0 / 0.0 | 0.01 / 0.02 (both) | - |
| sequence_1_10 with the front end | 1 | 0 / 0 | 0 / 0 | 2.0 / 1.2 | 0.02 / 0.02; 0.01 / 0.01 | 0.08 / 0.08; 0.07 / 0.07 |
| sequence_2_11 `SIMD=0` | 1 | 0 / 0 | 0 / 0 | 1.8 / 0.8 | 0.02 / 0.02; 0.02 / 0.02 | 0.08 / 0.08; 0.08 / 0.08 |
| all | 191 | 2 / 1 | 2 / 0 | | | |

(The times of the grace-time column count from the first pose, which is 1.0 s or more after the first frame; those
of the fixed window from the first frame.) Not ok with the fixed window: M024 (sequence_4_10) and M027
(sequence_1_20), both on stairs, ran away (scale not determined at either attempt); slow: M094 (tilt 1.1 deg), M123
(TUM-VI outdoors3 stairs, tilt 1.0 deg). With the grace time: M024 ran away; with the grace time and `VIAFIT=5`:
nothing ran away (`a13_viat5f5`; time to the first pose: 162 at 1.0 s, 6 at 1.5 s, 9 at 2.0 s, 5 at 2.5 s, 5 at 3.0 s, 3 at 4.0 s,
1 at 4.5 s).

## 5. Confirmation on full-length runs

One run per recording and variant: `out/jobs/st_full.sh out/jobs/st_full_A.list` (tag `STn`: `srif_init` v12,
`VIA=10`) and `st_full_B.list` (tag `STg`: v13, `VIA=10 VIAT=5`), 2 threads each, everything else as `srif/run.sh`;
scores by `tools/lamaria_score.py --fill` as `srif/score.sh`; table by `out/jobs/st_fulltab.py E2 Kref2 Kref3 STn
STg`. `E2`, `Kref2`, `Kref3` are runs of the reference configuration on disk: `E2` the reference, the other two
its rounding samples from the calibration study (not all recordings were run for them; sequence_2_11 has no score
in `Kref2`, which I take to be the `SIMD=0` sample that ran away, and `Kref3` has the scores of the `ROWCHUNKS=0`
sample `EX0r`: neither was verified from their run lists). [M]

Benchmark score (%):

| recording | E2 | Kref2 | Kref3 | `VIA=10` | `VIA=10 VIAT=5` | what the alignment did (fixed / grace) |
|---|---|---|---|---|---|---|
| R_11_5cp | 98.0 | - | - | 97.6 | 97.6 | accepted at once (same run) |
| R_12_10cp | 58.9 | 58.7 | 59.7 | 59.5 | 59.5 | accepted at once |
| R_13_15cp | 79.1 | - | - | 79.1 | 79.1 | accepted at once |
| sequence_1_19 | 80.9 | 83.8 | 81.4 | 83.9 | 81.8 | scale undetermined, taken at 1.5 s / accepted at 2.5 s |
| sequence_1_20 | 85.7 | 83.4 | 91.0 | 86.4 | 86.4 | accepted at once |
| sequence_2_11 | 45.6 | no score | 43.0 | 43.4 | 43.4 | accepted at once |
| sequence_2_12 | 43.5 | 44.8 | 43.3 | 41.9 | 44.3 | scale undetermined, taken at 1.5 s / accepted at 2.5 s |
| sequence_3_17 | 19.6 | - | - | 24.0 | 24.0 | accepted at once |
| sequence_3_18 | 27.3 | - | - | 27.7 | 27.6 | scale undetermined, taken at 1.5 s / accepted at 3.0 s |
| sequence_4_10 | 83.1 | 73.5 | 80.9 | 75.7 | 75.7 | accepted at once |
| sequence_4_11 | 51.4 | 49.5 | 49.6 | 47.0 | 47.0 | no parallax: start at rest |
| mean of the eleven | 61.2 | | | 60.6 | 60.6 | |
| mean of the six with three reference samples | 67.2 | 65.6 | 67.7 | 65.7 | 65.8 | |
| sequence_1_10 (set 1 test) | ran away | | (`S1r2`: ran away) | **runs** | **runs** | scale undetermined, taken at 1.5 s / no parallax at the second first-frame: start at rest at 2.0 s |

Error per 5 s window (%), R_01 .. R_07: E2 0.37 0.66 0.35 0.49 0.56 0.63 0.81 (mean 0.553); Kref2 mean 0.530; Kref3
0.544; `VIA=10` 0.37 0.49 0.35 0.50 0.58 0.63 0.76 (mean 0.526); `VIAT=5` 0.36 0.51 0.35 0.48 0.54 0.61 0.73 (mean
0.511; its windows start 1 s later). On these seven the alignment starts at rest on five (no parallax), and finds
rest with a tilt change on R_02 (5.5 deg) and R_04.

ATE (m), TUM-VI: room1 0.030 / 0.031 / 0.030 (E2 / Kref2 / Kref3), 0.030 with both new starts; corridor1 0.189 /
0.184 / 0.191, 0.204 and 0.205; outdoors4 0.823 / 0.965 / 0.877, 0.910 and 0.911.

Largest speed of every full-length run: 1.7 to 3.2 m/s (none ran away). Recordings whose alignment is accepted at
the first attempt give the same run with both variants, minus the first second of poses.

Reading [R]: the differences from `E2` are of the size of the differences between the reference samples; the mean
of the eleven is 0.6 below `E2` with both variants, which one run per recording cannot tell from zero (the three
reference samples differ by 2.1 in the mean of their six common recordings). A second sample of each variant would
be needed to say more; it was not run.

## 6. A trajectory that starts late and the evaluation tools

With `VIAT` the trajectory file starts at the first solved frame (1.0 to 4.5 s after the first frame of the tracks,
which is itself 0.3 s after the first image).

- **Control points seen early** [M] (`out/jobs/st_cpearly.py`, the 11 training recordings): one control point has
  detections before 5.3 s, on sequence_2_12 (first detection at 4.6 s: 21 of 367 detections before 5.3 s). It is
  not seen only there.
- **The official tool** [R, from its source `~/vio_ref/lamaria_official/src/lamaria/structs/control_point.py`,
  `utils/metrics.py`]: a detection whose image has no pose is skipped in the triangulation of its control point;
  a control point left without any posed detection (or whose triangulation fails) gets no position, its error
  counts as infinite and it scores 0 of 20 (it stays in the denominator); with fewer than three triangulated
  points the evaluation fails. So a late start costs rays of a control point and no control point.
- **Measured** [M] (`out/jobs/st_late.sh`): `E2` trajectories with their first 5 s removed: score 43.5 = 43.5
  (sequence_2_12, the one training recording with an early control point), 80.9 = 80.9 (sequence_1_19); CP@1m
  unchanged; pose recall R@1m 100.0 -> 99.5 (1_19), R@5m 98.3 -> 98.0 (2_12): the keyframes of the pseudo ground
  truth inside the missing seconds count as not recalled. `tools/lamaria_score.py --fill` fills only between
  consecutive poses less than 0.25 s apart, so it adds nothing before the first pose. `srif-eval ate` and `rpe`:
  same numbers within 0.07 % (window error) on sequence_2_12, 1_19 and R_01_easy.
- **Start test**: errors and times count from the first pose (section 2); time to the first pose in conclusion 5.

### The exposure transient at the start (coordinator's addition, checked on sequence_2_11 and R_07_medium)

The estimator has no exposure rule of its own: the rule of `tools/expo_t0.py` needs the saturated share of the
images, which only that tool computes. It was applied at the level of the run instead: the first frame of the run
is the first one at or after the tool's start time (`out/jobs/ex_t0.txt`), `START=<frames>`, and the grace time is
shortened by that wait (`out/jobs/st_expochk.sh`). First 5 s window of `srif-eval rpe`, as `report/exposure.md`
measures it (error in m / rotation in deg) [M]:

| | reference start (E2) | `VIA=10` at 0.3 s | `VIA=10 VIAT=5` at 0.3 s | exposure start + `VIA=10 VIAT` |
|---|---|---|---|---|
| sequence_2_11 (exposure settles at 0.55 s) | 0.538 / 9.30 | 0.043 / 0.21 | 0.043 / 0.21 | 0.036 / 0.31 (first pose 1.3 s) |
| R_07_medium (1.20 s) | 0.006 / 1.87 | 0.007 / 1.50 | 0.010 / 0.53 (first pose 1.0 s) | 0.010 / 0.22 (first pose 1.9 s) |

- sequence_2_11: the alignment alone covers it, started at the same 0.3 s inside the transient. [R] The 9.3 deg
  were not the exposure: the wearer walks at 0.8 m/s at 0.3 s, and the reference start takes that for rest.
- R_07_medium: the device is at rest at 0.3 s (no parallax: start at rest with the header's tilt, 1.6 deg off),
  so the alignment has nothing to correct and the first window keeps 1.5 deg; with the grace time the first second
  is not written and the first window has 0.53 deg; started at 1.2 s the alignment finds parallax, is accepted,
  and the window has 0.22 deg. Here the later start helps; whether through the exposure or through the motion that
  has begun by then, these two runs do not separate.
- So the exposure rule is not needed for either case to start, and improves the first seconds of one of the two.
  It is not part of the recommendation; to use it: `START` and `VIAT` as `out/jobs/st_expochk.sh` computes them.
  It was not run on the other recordings or on the start test.

## 7. Other candidates, and why they are not in the recommendation

- **Wide velocity prior, more iterations in the start-up window** (`VEL0`, `INITIT`): 13 of the 35 still run away
  (3.1), and with corners only a wide prior makes standing starts run away (3.4). [M]
- **Stillness test** (`STILL=1`: the zero-velocity prior only when the first 0.5 s are quiet, else `VEL0M`):
  28 of the 35 still
  run away (the stillness test only widens the prior, it gives no velocity). Only a third of the still starts can be told (3.3). [M]
- **Velocity from the stereo points of the first frame** (`VINIT`): there are too few: 9 of 700 points at the
  start of M003, 6 of them observed in the next frame; with `VINIT=3` 28 of the 35 still run away [M]
- **Later first frame** (`START=n`, or the tracker's `t0`): on sequence_1_10 a first frame at 1.3 s or 2.3 s runs with
  the reference start (the wearer nearly stands then); it is no cure for a start in motion (every mid start of the
  test is a later first frame). [M] With the grace time the first frame moves only when the alignment asks for it.
- **Front end later** (`PHSTART=s`: corners alone for the first seconds): 5 of the 35 still run away with
  `PHSTART=2`, which is what corners alone do (6), not better; the alignment needs the same wait and gives the
  velocity as well
- **Admission of points on depth information instead of age.** Not built as a switch of its own. [R] With the
  alignment the question changes: every track with three frames gets a distance from frames that are right, and
  the first solve starts from there; `PROB=0` alone makes no difference (34 of 35).
- **Health check with restart** (`RESTART=k`, `HCREJ`, `HCGATE`, `HCV`, `HCBA`, `HCBG`; the frames before the new
  start are filled by inertial integration backwards, `back_fill`). [M] What separates the runs that run away
  after the first solves (1-4 s, `out/jobs/st_health2.py`): frames in a row with every step refused (15-31 in the
  runaways of v9, 0-2 in 90 % of the others, up to 13-31 in three that end well), share of observations gated
  (0.25-0.43 against a median of 0.12, but 0.25-0.40 in six corner-only true starts that are fine). With
  `RESTART=2 HCREJ=6` on the fixed window (`a12_via10h`): 7 restarts; M027 is saved; C04 (sequence_1_5,
  corner-only true start), fine without, is restarted at 1 s and runs away; M024 is not caught. With `HCREJ=12` on the eight starts
  concerned (`h12`): C04 is left alone, three good starts are still restarted (and survive), M024 and M027 are not
  caught. No setting tried saves more than it costs. Not recommended. It was not tried
  together with the grace time.

## 8. Switches and code changes (for porting)

All in `srif/core_init` (copy of `srif/core` of 2026-11-24 07:15; `srif/Cargo.toml`: `"core_init"` added to
`members`; `core_init/Cargo.toml`: package `srif-init`, binary `srif_init`). Every change is behind a switch that
is off by default; with the switches off `srif_init` v13 gives the trajectory, the observation log and the log
lines of `build/srif_u1` on the first 300 frames of R_01_easy [M] (`out/jobs/st_bit.sh out/jobs/st_bin/v13`; also
checked for v0, v1, v2, v4, v5, v7, v9, v11, v12). The changes were applied by the scripts
`out/jobs/st_patch2.py` .. `st_patch15.py` (each one states what and why) and a few direct edits; the copy as it
is is the reference.

| switch | default | what |
|---|---|---|
| `VIA=k` | 0 | alignment of the first k + 1 frames (section 4); `VIASTEP` (5), `VIAMAX` (19): frames to the next attempt, last frame; `VIAFIT` (6), `VIAPAR` (0.03 rad), `VIASCALE` (0.2), `VIAOCC` (0.05), `VIAVEL0` (2 m/s), `VIATILT0` (0.05 rad); `VIADBG` (set): its steps in the log |
| `VIAT=s` | 0 | grace time: new first frames `VIABASE` (10) frames apart while the last attempt ends within s seconds; no pose before the first solved frame |
| `INITIT=n`, `INITITS=s` | 0, 3 | n Gauss-Newton iterations per solve during the first s seconds (same names as in `core_cal`) |
| `INITGATE=x` | 0 | gate of the newest frame during the first `INITITS` seconds (negative: none) |
| `PHSTART=s` | 0 | the photometric front end starts s seconds after the run |
| `STILL=1` | 0 | prior of the first state by a stillness test: `STILLWIN` (0.5 s), `STILLG` (0.2 rad/s), `STILLA` (0.3 m/s2); moving: `VEL0M` (2), `TILT0M` (0.05) |
| `VINIT=n` | 0 | velocity of the first frame from the points with stereo depth there, tried at the next n frames; `VINITMIN` (10), `VINITSD` (0.3) |
| `START=n` | 0 | the run starts at frame n of the tracks file (attitude from the inertial samples around it); the frames before it by inertial integration backwards (not with `VIAT`) |
| `RESTART=k` | 0 | health check and at most k restarts, `RESTARTDT` (1 s, doubled) later each; `HCWIN` (5 s), `HCREJ`, `HCGATE` + `HCGATET` (3 s), `HCV`, `HCBA`, `HCBG` + `HCBT` (1 s) (all 0: off) |
| `STDIAG=n` | 0 | diagnostic: one line `STD ...` per frame for the first n frames |
| `INITV`, `INITVB`, `INITQ`, `INITBA`, `INITBG` | - | diagnostic: parts of the initial state from the environment |

| file | function | change |
|---|---|---|
| `src/start.rs` | (new file) | `Brk::start_diag` (STDIAG); `still_test`; `att_from_acc`, `att_at` (START); `back_fill`; `Health` (RESTART); `Brk::vel_init` (VINIT); `via_depth`, `Brk::via_set`, `via_cost`, `via_gn`, `via` (VIA) |
| `src/lib.rs` | - | `pub mod start;` |
| `src/config.rs` | `Config`, `from_env`, `defaults` | fields `st_diag`, `init_it`, `init_its`, `init_gate`, `v_init`, `v_init_min`, `v_init_sd`, `ph_start`, `via`, `via_sd` (unused), `via_step`, `via_max`, `via_t`, `via_base` |
| `src/brk.rs` | `Brk`, `Brk::new` | fields `vinit_done`, `via_state` (0 pending, 1 done or given up at this frame, 2 earlier), `via_next`, `via_final`, `via_rebase` |
| `src/io.rs` | `load` | before the prior of the first state: `START` (attitude from `att_at`, position and velocity zero); `INITQ`, `INITV`, `INITVB`, `INITBA`, `INITBG`; `STILL` (`tilt`, `v0` of the prior become `TILT0M`, `VEL0M` when not still) |
| `src/optimize.rs` | `solve` | number of iterations: `INITIT` during the first `INITITS` seconds |
| `src/optimize.rs` | `add_frame` | the photometric hook is skipped while the alignment is pending and before `PHSTART`; before `self.solve()`: the VIA block (returns without solving while pending; calls `via`; gives up, or sets `via_rebase`), the `VINIT` call; `gate1` = `INITGATE` or `GATE` in the gate of the newest frame; `else if cfg.gate > 0.0` became `else if cfg.gate > 0.0 && cfg.gate_mode != 1` (same behaviour with the switches off); `start_diag` at the end |
| `src/main.rs` | `run` -> `run` + `run_from` | `run` loops over the attempts (RESTART, and the new first frames of `VIAT`; `START` set in the environment for the next one; the tracks file is read again each time); in `run_from`: the frame loop starts at `start`; `via_final` set from the grace time; return for a new first frame when `via_rebase`; trajectory lines are held back while the alignment is pending, the health check can fail or the frames before `start` are not filled; `Health::check` and the restart code; `back_fill`; the lines of the frames before the alignment written again from the window (`VIA` alone) or dropped (`VIAT`); held lines flushed at the end |

Limits of what was tested: the alignment was run only with the reference configuration (points not lifted,
`HOST=1`, CPU, corner tracks present). It needs `HOST=1` (the origin of a point must follow its host) and corner
tracks (with `PHOTO=2` there are none: it gives up). Not run with `LIFT`, the GPU paths or single precision.

Tools: `tools/starttest.sh`; `out/jobs/st_lib.py` (references, errors), `st_eval.py` (table), `st_mkclips.py`,
`st_mktracks.sh` (list and tracks), `st_oracle.py`, `st_truth.py` (true start states), `st_one.sh` + `st_trace.py`
(one start frame by frame), `st_viachk.py`, `st_viafit.py`, `st_viascale.py`, `st_viaacc.py`, `st_viaout.py` (the
alignment against the truth, its outcomes), `st_health.py`, `st_health2.py`, `st_still.py`, `st_refchk.py`,
`st_cpearly.py`, `st_late.sh` (late start and the scoring), `st_sat.py`, `st_bit.sh`, `st_build.sh`, `st_q.sh`
(queue of start tests), `st_full.sh`, `st_fulltab.py` (full-length runs and scores), `st_figs.py` (figures).

## 9. What could not be determined, and open points

- **M024 (stairs, sequence_4_10)** runs away with every variant. With the grace time and `VIAFIT=5` it starts (first pose at 3.0
  s). The threshold 5 was chosen after seeing this start: of the accepted alignments of `a13_viat5` it refuses
  two, this one and one good one; one start decides it, and the start test that chose it is the one that judges it.
- **The scale in a window of 1 to 1.5 s is the weak point of the alignment**: it comes from the accelerations of
  the gait alone. The grace time turns an undetermined case into a wait rather than a guess: of the 28 starts
  whose first attempt is refused, 21 get an alignment with the scale determined later, 6 find no parallax later
  (start at rest), 1 gives up at 4.5 s; with the fixed window 19 were accepted with the scale undetermined. The
  points with stereo depth are not used (the front end waits); using them would need the front end to follow
  points during the alignment window, which is what failed in the first place.
- **The truth at the true start of R_01 .. R_07** is not known before 0.6 s (the reference `pgt.txt` repeats its first
  pose); the header of R_02_easy is 10.8 deg off that repeated pose, the alignment changes it by 5.5 deg and finds
  rest with a fit of 1.6 sigma. Whether 5.5 or 10.8 is right I cannot say.
- **Time of the alignment** was measured with one thread on a machine at load 12-20 (median 1.0 s per attempt);
  not measured alone, nor with more threads; it was not optimized (numerical Jacobians, 117 candidates). A new
  first frame under `VIAT` reads the tracks file again (not timed separately).
- **The health check** has no setting that helps more than it hurts on this test (section 7).
- **Calibration states at the start** (focal lengths etc.) are the other agent's subject; one run each: the start of sequence_1_10 with
  `CAL=r0t0r1t1i0i1 CALINT=f` runs away with the reference start and runs with `VIA=10` (20 s; `p_f_ref`,
  `p_f_via`). Nothing else was tried with calibration states.
- **Rounding spread of the confirmation runs**: one run per recording and variant; the comparison rests on the
  spread of the existing reference samples (section 5).
- **Images of sequence_1_10.** The copy restored into `~/data/lamaria/sequence_1_10/raw` was deleted 8 minutes
  later by the set-N pipeline (`tools/setn.sh makespace`: it frees the images of finished recordings when it
  needs space). The second copy is outside its reach, `~/data/lamaria/dl/sequence_1_10/st_conv/raw` (7.6 GB; use
  `PHDIR=<that>`), and should be deleted when no longer needed (`rm -rf ~/data/lamaria/dl/sequence_1_10/st_conv`).
  The `.vrs` was deleted after the conversion, so the exposure data of this recording (`expo.csv`) were not made;
  its transient was read from the images instead (`out/jobs/st_sat.py`).

## 10. Follow-up (2026-11-25): the start when the alignment is not determined (`VIARULE=1`)

Asked: the fallback "no parallax -> start at rest" starts the filter at rest while the wearer walks, and the
consolidated configuration (Aria profile: start + calibration start + row time + Earth) diverges on it
(sequence_1_4). Find the rule, implement it, show it. Crate `srif/core_start` (package `srif-start`, binary
`srif_start`, feature `vrs`; copy of `srif/core` of 2026-11-25), frozen binaries `out/jobs/st2_bin/v6` (every
measurement below; merged into `srif/core` as `build/srif_u4` by the coordinator) and `v7` (v6 plus one branch,
10.4; the source tree of `core_start` is v7). Everything
run: `out/jobs/st2_status.txt`; scripts and tables `out/jobs/st2_*`. [M] measured, [R] reading.

### 10.1 Conclusions

1. **The rule (one switch, `VIARULE=1`, on top of `VIA=10 VIAT=5 VIAFIT=5`; small change: `start.rs`, one field in
   `brk.rs`, six lines in `main.rs`).**
   - *At rest* only when the solution uses little parallax (`VIAPAR`, as before) AND there is a second sign of
     standing: the fit itself is slow (`VIARESTV`, 0.3 m/s) OR the accelerometer is quiet (`VIAQUIET`, sd of the
     accelerometer vector over the frames below 1.2 m/s2). Then exactly the old start at rest.
   - *Accepted* as before (tracks fit, parallax, scale test), and only if the tilt change is below `VIATILTMAX`
     (6 deg).
   - *Otherwise refused, and the grace time is used*: next attempt, next first frame. The old rule ended the
     grace time at the first attempt with little parallax, before it even looked at the fit.
   - *At the end of the grace time* the last candidate is taken if its tracks fit (binary v7: and it has
     parallax); if not, the candidate of the previous first frame carried over to this one (`VIACARRY`, body-frame
     velocity); if there is none, zero velocity (quiet accelerometer: the old start at rest; else a prior of 1 m/s,
     `VIAWIDE0`).
   - *The velocity prior follows the alignment's own uncertainty*: sd along v0 = |v0| x `VIAREL` / (scale test - 1),
     at most `VIARELMAX` x |v0|, never below `VEL0`; across v0 it stays `VEL0` (a carried candidate: `VIARELMAX`
     x |v0| all around). `VIAREL` = 0.025 from the measured errors (10.2, item 4).
2. **The listed failures are gone** [M]: sequence_1_4 with the Aria profile runs (start test with the front end:
   speed 23 m/s -> 1.4; full length: diverged in both samples -> runs); the lost turn-test clips
   R_12_10cp c5 and sequence_2_11 c4 run; the marginal start of sequence_1_15 (started at rest) now starts from the
   alignment's candidate. sequence_1_10 is untouched (rest, |v0| 0.09: trajectory bit-identical).
3. **No start that runs today is lost** [M]: 191-start test: 0 ran away under the old and the new rule, in the Aria
   profile and in the default. With the Aria profile 164 of the 191 starts are bit-identical under both rules; of the 27 others 21 differ
   only by the wider prior and 6 by the decision (10.3). Turn test: all 28 clips run in every configuration tried
   (before: 27 in the default and 27 with the Aria profile).
4. **With the rule off the binary is `build/srif_u3`** [M]: 300 frames of R_01_easy in the default and in the Aria
   configuration (trajectory, observation log, log lines), and 10 start-test starts whose alignment is accepted,
   refused or started again from a later frame (trajectory and VIA lines; `out/jobs/st2_idcmp.sh`).
5. **What the evidence says about the questions asked** (10.2): the ratio "cost at rest / candidate" does not tell
   walking from standing; parallax does, best of all single quantities, but not alone; a refused candidate is
   nearly always much nearer the truth than rest; the scale test's value predicts the size of the velocity error;
   two consecutive attempts that agree are not thereby right; the stereo observations are already in the cost
   where the tracks have them, and on Aria they are too few to fix the scale.

### 10.2 The decision logic on the cases (question a)

Table of every attempt of the start test against the reference speed: `out/jobs/st2_att_d1.txt`,
`st2_ana_d1.txt` (diagnostic binary v1 with `VIADIAG=1`; old rule).

1. **Is "rest" justified when the cost at rest is many times the candidate's? Yes, often** [M]. "Cost at rest" is
   the cost at zero velocity with the header's tilt, on all tracks; "best candidate" is on a subset of about 60
   tracks, so the two numbers of the log line are not comparable (sequence_1_4: 53593 against a final cost of 17680
   on the same tracks, a factor 3, not 13). With the tilt optimized at zero velocity the ratio to the final cost of
   standing starts overlaps that of moving ones (R_03_easy, standing at 0.01 m/s, reaches 9.75 with a fit of 0.03
   m/s). The corners are precise enough that 3 cm/s lower the cost tenfold; the ratio says "the velocity is not
   exactly zero", not "it is large". Of the single quantities, a threshold on the parallax separates standing from
   moving attempts best, one on the accelerometer sd next, one on the ratio worst.
2. **What the low-parallax class holds** (all started at rest under the old rule): mostly standing starts, and a
   few moving ones. Walking among them: sequence_1_4 (fit 0.86 m/s), sequence_1_15 (fit 6.0 m/s with tracks fitting
   to 6.7 sigma: refused, had the fit test come first), sequence_1_11 (accelerating), M086 (0.5 m/s at its first
   frame; fit 0.52, right to 0.03). And standing starts with a fake fast fit (fits of 0.3 to 4.6 m/s, tilt changes up
   to 15 deg: the scale-tilt valley with far points), which is what the parallax test was made for. The
   accelerometer separates these two groups (10.2.1 below).
3. **Scale not determined: the candidate is good, rest is not** [M]. The attempts refused for the scale have
   velocity errors well below the walking speed: starting at rest instead is an error of the full speed. The
   turn-test clip sequence_2_11 c4 (in the configuration with calibration start and row time) is the case: a series
   of refused candidates close to the reference speed at the first frame, then too few tracks, then rest.
4. **The scale test's value predicts the error** [M] (attempts with a fit below 5 sigma and parallax): the velocity
   error relative to |v0| falls as the scale test's value rises above 1. So an alignment accepted just above the
   threshold 1.2 is wrong by more than the prior says, and the threshold decides between two behaviours that the
   data do not separate. The prior law `VIAREL / (ratio - 1)` is this relation (90 % point to sd). In-sample.
5. **Agreement between consecutive attempts is no certificate** [M]: in the turn-test clip R_12_10cp c5 (same
   configuration as in item 3) the two attempts from the same first frame agree with each other and are both far
   from the reference speed. The two attempts share 11 of their 16 frames. Not used.
6. **Large tilt change** [M, few cases]: of the attempts with parallax and fit, the few with a tilt change above 6
   deg have clearly larger relative velocity errors than the others; R_12_10cp c5 with the row-time model was
   accepted with a large tilt change and a speed far from the reference. Cost of the guard on the start
   test: 4 attempts refused, of which 3 were right (0.03-0.05 m/s) and one wrong by 1.16 m/s; two starts begin 1 s
   later (M060, M135), none worse.
7. **Stereo** [M]: the tracks seen by both cameras are in the alignment's cost already (their observations fix the
   distance). On Aria an attempt has few of them among its 100-370 tracks (none in some attempts), on TUM-VI many;
   attempts refused for the scale are much more frequent on Aria than on TUM-VI; that the two-camera tracks make this
   difference is a reading [R] (the devices differ in more). The front end's stereo points do not exist yet at the
   alignment (it waits for it). Taking the scale from stereo on Aria would mean running the front end's stereo
   search before the alignment: not a small change, not tried.

### 10.2.1 The accelerometer threshold `VIAQUIET`, plainly

The threshold is looked at only for an attempt with little parallax AND a fit faster than 0.3 m/s; every other
attempt is decided without it. Over all start tests (191 + 18 starts, both configurations) that happens in 12
starts [M]:

| side | starts (sd of the accelerometer vector, m/s2) | reference speed | what the rule does |
|---|---|---|---|
| below 1.2: at rest | sequence_1_5 (0.13), M040 (0.18), sequence_1_13 (0.25), sequence_1_12 (0.44), M045 (0.45), M039 (0.57), M037 (0.66), M033 (1.08), M038 (1.08) | standing or nearly; their fits say 0.3-5.1 m/s | exactly the old start at rest (bit-identical runs) |
| above 1.2: not at rest | sequence_1_4 (2.2 and 2.5), M086 (3.9), sequence_1_15 (2.7-4.5) | walking | refused, the grace time goes on |

The nearest standing starts are M033 and M038, 10 % under the threshold; the nearest walking one is sequence_1_4
at 2.2. Nothing lies between 1.08 and 2.2, so any threshold in that range gives the same results on these data,
and the data cannot say where in it the line belongs. What each side costs when the line is crossed wrongly:
- **A standing wearer above the threshold** (head movement, with a fake fast fit): the start waits for later
  attempts instead of starting at rest. If one of them is at rest by the other test (fit below 0.3 m/s) or is
  accepted, the cost is a first pose up to 3.5 s later. If none is, the end of the grace time decides: binary v6
  (the one merged) then takes the last candidate WITH its velocity when its tracks fit, which for a fake fit of
  several m/s is worse than the old rule; binary v7 (10.4) starts at zero velocity with a prior of 1 m/s instead,
  which is the old start with a wider prior. No start of the measurements reaches this point.
- **A walking wearer below the threshold** (smooth walk, far scene, fast fit): started at rest as the old rule
  did, i.e. today's failure is kept for that start. Such accelerometer values do occur in some moving attempts,
  but none of those attempts had little parallax together with a fast fit.
With v7 the first error is cheap and the second is the failure this work was asked to remove, which is why the
threshold sits at the lower end of the empty range (1.2) and not in its middle.

### 10.3 Measurements (question c)

**Start test, 191 starts, 230 frames** (`out/jobs/st2_res_{Ao,An6,So,Sn6}.txt`; attempts `st2_att_*.txt`;
start by start `st2_same_A6.txt`, `st2_same_S6.txt`). Velocity error at 5 s and displacement error at 5 / 20 s
over the runs: median, 90 %, largest.

| configuration | rule | ran away |
|---|---|---|
| Aria profile | old | 0 |
| Aria profile | new | 0 |
| default (S) | old | 0 |
| default (S) | new | 0 |

Time from the first
frame to the first pose, Aria profile, new rule: median 1.0 s, largest 4.5 s (158 starts at 1.0 s; old rule: 162
starts at 1.0 s); 293 attempts against 277.
Old against new, start by start (same binary, same threads). Aria profile: 164 identical trajectories; 21 differ
only by the prior (sd along v0 0.10-0.24 m/s; all verdicts unchanged, errors within 0.01); 6 by the decision.
Default: 161 identical, 24 by the prior only (sd up to 0.26 m/s; verdicts unchanged; largest change of an error:
M114, displacement at 5 s 0.13 -> 0.31 m), the same 6 by the decision. The six, with the Aria profile:

| start | old rule | new rule | displacement error at 5 s (m) |
|---|---|---|---|
| C14 sequence_1_15 | rest at frame 10 (fit 6.9 m/s, 6.6 sigma) | 7 refusals, taken at the end, 0.53 m/s, prior 0.26 | - |
| C03 sequence_1_4 | rest at frame 15 | accepted at frame 35, 0.67 m/s | - |
| M086 turn (0.5 m/s) | rest at frame 10 (fit 0.52, right) | accepted at frame 15, 0.52 m/s | 0.08 -> 0.02 |
| M060, M135 turns | accepted at frame 10 | refused twice for the tilt change, accepted at frame 20 | 0.06 -> 0.04, 0.05 -> 0.12 |
| M124 TUM-VI stairs | given up at frame 45, rest | zero velocity, prior 1 m/s | 0.48 -> 0.48 |

**The 18 true starts of set 1 with the front end** (new list `out/jobs/st2_starts.txt`, V00-V17; the start test's
C starts are corners only), Aria profile: old rule sequence_1_4 ran away (speed 23 m/s, the failure asked about);
new rule none (0 of 18; sequence_1_4 largest speed 1.4 m/s; `st2_res_vAo.txt`, `st2_res_vAn6.txt`).

**The cases one by one.**
- sequence_1_4, Aria profile, front end. Old: refused (scale, 1.08 m/s), "no parallax" at frame 15 with a fit of
  0.84 m/s -> rest -> runs away from pose 76. New: refused (scale); refused (no parallax, not at rest:
  accelerometer sd 2.5); new first frames at 1 s and 2 s (0.31, 0.29, 0.83 m/s, scale test 1.05-1.08); accepted at
  frame 35 (0.67 m/s, scale test 1.29). Full length: runs in both samples, largest speed 2.2 m/s (old rule: diverged / diverged).
- sequence_1_10: two refusals (0.23 m/s), then little parallax with a fit of 0.09 m/s: rest, as before; the
  full-length run with the Aria profile and the new rule is bit-identical to the stored old one (S1c).
- sequence_1_15, Aria profile, front end: old rule rest at frame 10 (it runs; marginal). New: six attempts refused
  for the fit (2.3-8.3 m/s at 6.6-10 sigma), one for the scale, the last taken at the end of the grace time (0.53 m/s,
  scale test 1.03, prior 0.26 m/s along). Full length: runs in both samples, as with the old rule.
- R_12_10cp c5 (start + calibration + row time, as the consolidation study): the old rule accepts a fast candidate
  with a large tilt change and is lost. New: that attempt is refused for its tilt change, later ones for the scale,
  and a candidate near the reference speed is accepted at the end of the grace time: the clip runs.
- sequence_2_11 c4 (same configuration): refusals for the scale, then too few tracks; the velocity of the last
  refused candidate is carried to the last first frame: the clip runs.
- M024, M027 (stairs): unchanged, bit-identical (accepted at the fifth and third attempt as before).

**Turn test, 28 clips, alignment inside the clip** (`out/jobs/st2_tt_{sn6,pn6,an6}.txt`, binary v6; old rule:
the stored tests `MG2s`, `CAscp`, `CAscpen` of the merge and consolidation studies, other binaries of the same
code; the losses of `CAscp` were reproduced exactly with binary v3 of this crate and the rule off
(`st2_tt_po.txt`); comparison `st2_ttcmp.py`):

| configuration | clips that run, old -> new | mean abs error on the clips both run (deg) | clips unchanged to 0.005 deg | the lost clips with the new rule (deg) |
|---|---|---|---|---|
| default (S) | 27 -> 28 | 0.505 -> 0.504 | 22 of 27 | sequence_2_11 c4 -0.55 |
| Aria profile | 27 -> 28 | 0.189 -> 0.190 | 21 of 27 | sequence_2_11 c4 +0.02 |

With the calibration start and the row time (the consolidation's configuration with the thermal table) the clips
that were lost run as well, and the others are equivalent under both rules. Largest change of a clip that ran
before: 0.08 deg (R_12_10cp c5 with the Aria profile, -0.38 -> -0.46).

**Full length, set 1 test recordings** (2 threads; a / b: second rounding sample
`ROWCHUNKS=0`): whether the run reaches the end.

| recording | Aria profile, old rule (stored `S1c` / `S1c2`) | Aria profile, new rule | default, old rule (stored `S1n` / `S1n2`) | default, new rule |
|---|---|---|---|---|
| sequence_1_4 | diverged / diverged | runs / runs | runs / runs | runs / runs |
| sequence_1_15 | runs / runs | runs / runs | runs / runs | not run |
| sequence_1_10 | runs / runs | runs (trajectory bit-identical to `S1c`; second sample not run) | runs / runs | not run |
| sequence_1_2 | runs / runs | runs / runs (both trajectories bit-identical to the stored ones) | runs / runs | not run |

sequence_1_10 and sequence_1_2 start at rest under both rules, so the new rule gives the same runs (and the same
bits at 2 threads as the stored runs at 4).

**Guards.** Every true start of R_01..R_07 (T00-T06) and of TUM-VI (U00-U10) is bit-identical under both rules over
the 230 frames of the start test, in the default configuration and with the Aria profile; the rule acts only before
the first solve, so their full-length runs are the same runs. Checked directly at full length in the default
configuration: corridor1 (ATE 0.205 m under both rules, 2966 poses identical: the change does not move it; the
0.205 against 0.184-0.191 of the old reference is the alignment's own, section 5) and R_02_easy (5 s window error
0.51 %, ATE 0.071 m, 1473 poses identical). room1 and outdoors4 were not run again (identical starts). Regression suite pointed at `srif-start` (source of v7; `out/jobs/st2_regress.sh quick`, builds and unit tests in double and single precision, GPU tests skipped): REGRESS PASS, 31 checks, every stored reference exact.

### 10.4 Recommendation, switches, files (question d)

Recommended: **`VIARULE=1`** added to the defaults of `srif/run.sh` (it acts only with `VIA`), all its parameters
at their defaults:

| switch | default | what |
|---|---|---|
| `VIARULE=1` | 0 | the rule of 10.1 (`start.rs`, `Brk::via`: block `if rule`) |
| `VIARESTV` | 0.3 m/s | little parallax and a fit slower than this: at rest |
| `VIAQUIET` | 1.2 m/s2 | little parallax and the sd of the accelerometer vector over the frames below this: at rest |
| `VIATILTMAX` | 6 deg | an alignment with a larger tilt change is not accepted before the end of the grace time |
| `VIAREL`, `VIARELMAX` | 0.025, 0.5 | sd of the velocity prior along v0 = |v0| x `VIAREL` / (scale test - 1), at most `VIARELMAX` x |v0|, at least `VEL0` (`VIAREL=0`: the prior stays `VEL0` for accepted alignments) |
| `VIAWIDE0` | 1 m/s | prior sd of the start at zero velocity when nothing usable was found and the accelerometer is not quiet |
| `VIADIAG=1` | 0 | diagnostics in the VIA line without changing the decision: cost at zero velocity with the tilt optimized, inertial statistics, tracks seen by both cameras |
| `VIACARRY` | - | set by `main.rs` itself at a new first frame (body-frame velocity of the refused candidate); not for the command line |

Files of `srif/core_start` that differ from `srif/core`: `Cargo.toml` (package and binary name only);
`src/start.rs` (`Brk::via`: the fallback at "too few tracks", the diagnostics before the final `via_set`, the block
`if rule` before the old tests; new functions `via_inertial`, `via_prior`, `via_fallback`); `src/brk.rs` (field
`via_carry`); `src/main.rs` (`run_from`: `VIACARRY` set or removed where a new first frame is decided). Workspace:
`"core_start"` added to the members of `srif/Cargo.toml`. The changes in order: `out/jobs/st2_patch1.py` ..
`st2_patch5.py`.

**Binary v7, recommended on top of what was merged** (`out/jobs/st2_patch6.py`, `start.rs` only, 5 places in the
block `if rule`): at the end of the grace time a candidate without parallax is not taken with its own velocity
(and not carried to the next first frame); the start falls back as when nothing fits. Reason: 10.2.1, first
case. Against v6 the 191 start-test trajectories are bit-identical in both configurations (`st2_same.py An6 An7`, `Sn6 Sn7`): no measured start reaches the branch, so every number of this section holds for v7 as well. With the rule off v7 is `build/srif_u3` on the 300 frames of R_01_easy (default and Aria).

How the prior is widened (`via_prior`): the first frame's prior sits in the square-root block since the first
frame was added and nothing is solved while the alignment is pending. With calibration states the block is
re-triangularized between frames (another factor of the same information), so the function checks the block as
information (no coupling with other columns beyond 1e-9 of its largest entry, zero right-hand side, block^T block
equal to the inverse prior covariance to 1e-9) and writes a factor of the new inverse covariance in its place; if
the check fails it leaves the prior and says so in the log (never seen with v6: 0 of 191 x 2 starts).

### 10.5 Not determined, and flags

- **Thresholds chosen in-sample**: `VIAQUIET` (12 starts, 10.2.1), `VIATILTMAX` (5 + 1 cases), `VIAREL` (the
  table of 10.2 item 4), `VIARESTV`. The start test is the sample they were chosen on; the turn-test clips, the
  set 1 starts with the front end and the full-length runs are not.
- **A refused candidate is forgotten when the later attempt from the same first frame does not fit**
  (`via_carry` is reset): the fallback then has nothing to carry. Seen once (M124: zero velocity with the 1 m/s
  prior; result as before). A two-line change; not made, to keep the measured binary.
- **Rounding**: an alignment accepted as before with an unchanged prior leaves the same bits (v6); with a widened
  prior the run is another run (differences of the start-test errors within 0.01 on the 21 such starts).
- **A candidate taken at the end of the grace time has no bound on its speed** beyond 10 m/s: one refused
  attempt of the data (M027, first attempt: 6.7 m/s where the reference has 1.1, tracks fitting at 2.8 sigma,
  scale test 1.02) would have been taken with a prior of 3.3 m/s along it, had it been the last (the old rule: with
  0.1 m/s). Not seen as a last attempt; no guard was added.
- **Time**: one attempt costs about 0.5-1 s on one thread, and the new rule makes more of them (293 against 277
  attempts on the 191 starts, Aria profile).

## 11. Follow-up (2026-11-25 evening): the end of the grace time on sequence_3_12 (`VIARULE=2`, `VIASN`)

Asked: sequence_3_12 (set 3 test) diverges with the current default (`VIARULE=1`) in both rounding samples; fix the
choice at the end of the grace time without breaking the starts that work. Crate `srif/core_start` (package
`srif-start`, binary `srif_start`; a fresh copy of `srif/core` = `build/srif_u5`), frozen binary `out/jobs/sx_bin/v1`
(every measurement below). Scripts, logs, tables: `out/jobs/sx_*`; runs: tags `SX*`; status `out/jobs/sx_status.txt`.
[M] measured, [R] reading.

### 11.1 Conclusions

1. **What went wrong** [M]. In the first 4.5 s of sequence_3_12 the wearer walks while looking down at a phone and
   a watch held in both hands, turning the head hard for the first 3 s (|w| 1-2.3 rad/s; quiet from 3.0 to 4.5 s,
   |w| below 0.5). The eight attempts of the alignment (table 11.2): the two from the first frame at 1.0 s found
   0.34 / 0.40 m/s but their tracks did not fit (9.4 / 7.4 sigma); the two from 2.0 s found 4.2 / 4.0 m/s with
   tilt changes of 14 / 9 deg; the first from 3.0 s (frame 40) found 0.58 m/s (fit 2.8 sigma) and was refused only
   because the scale was not determined (scale test 1.025); the second from 3.0 s (frame 45) found 6.85 m/s with a tilt change of 9.7 deg (fit 3.1, scale
   test 1.005), and being the last attempt of the grace time it was taken (rule 1: last candidate whose tracks fit
   and that has parallax), with a prior of 3.4 m/s along it. The filter started at 7.9 m/s and never came back.
   The rule broke two of its own principles there: it took a candidate that its acceptance test refuses for the
   tilt change (`VIATILTMAX` 6 deg), and it threw away the candidate of the same first frame 0.5 s earlier, which
   passed every other test.
2. **The new rule, in words (`VIARULE=2`; everything of rule 1 kept).**
   - *No start faster than a walking head* (`VIAVMAX`, 3 m/s): such a candidate is neither accepted nor taken.
   - *Plausible* = passes every test of the acceptance except the scale (tracks fit, parallax, tilt change below
     `VIATILTMAX`, speed below `VIAVMAX`). Only plausible candidates are taken at the end of the grace time, kept,
     or carried to the next first frame; an implausible later attempt does not erase a plausible earlier carry.
   - *At the end of the grace time*: the last candidate if plausible; else the plausible candidates refused earlier
     from the same first frame, latest first, each judged again on all frames of the present window (tracks
     re-fitted at that velocity and tilt: they must fit and have parallax); else rule 1's fallback (carried
     candidate; else zero velocity, at rest when the accelerometer is quiet, else with a 1 m/s prior).
   - Separate switch, *safety net* `VIASN=s` (off by default): within s seconds of the filter's start a speed above
     `VIASNV` = 4 m/s restarts the run from that frame (new alignment, new grace time; at most `VIASNK` = 2 times).
3. **sequence_3_12** [M] (full length, two rounding samples): rule 1 diverged / diverged; **rule 2: runs to the end
   in both samples** (the frame-40 candidate re-fitted on 16 frames: fit 4.05 sigma, taken with 0.58 m/s, prior
   0.29 m/s along; first pose 4.8 s; largest speed 1.82 m/s); rule 1 with the safety net `VIASN=10`: runs too
   (restart at frame 45 when the first solve gives 7.9 m/s, start accepted at frame 65 with 0.76 m/s; first pose
   6.8 s).
4. **Nothing else changes** [M]: the 191-start test, Aria profile and default configuration: 191 of 191 trajectories
   bit-identical between `VIARULE=1` and `VIARULE=2` (same binary), and `VIARULE=1` of the new binary bit-identical
   to the stored test of `srif_u5`'s source (`ST2An7`, 191 of 191); the 18 set-1 true starts with the front end:
   18 of 18 identical; the two turn-test clips that rule 1 repaired (R_12_10cp c5, sequence_2_11 c4; Aria profile
   and start + calibration + row time): identical; R_01_easy 300 frames: identical to `srif_u5` (both profiles,
   trajectory, observation log, log lines); **full length, set 1 (20 recordings) and the set 3 subset (11), two
   samples each: 60 of 60 trajectories bit-identical to the stored runs of the current default (`S1d`, `S3d`)**,
   so every result is unchanged; the only recording that changes is sequence_3_12 (diverged -> runs in both samples).
5. **Safe to make the default?** Rule 2: yes on this evidence. It acts only where rule 1 would take an implausible
   candidate or accept a start faster than 3 m/s, and of everything measured only sequence_3_12 gets there; every
   other start test, clip and full-length run is bit-identical. The safety net `VIASN=10`: it never acts in a
   measured good start (largest speed within 10 s of the filter's start: 2.44 m/s over the 382 start-test runs of
   rule 2, 1.75 m/s over the 64 full-length runs of 11.3; its threshold is 4 m/s), it rescued sequence_3_12 under
   rule 1 on its own, and its cost is the poses before the restart. I recommend it as a second line behind rule 2,
   knowing that it rests on one case (a judgement, 11.5).
6. **In-sample**: the case that motivated rule 2 is the one it is shown to fix; the 3 m/s bound and the 4 m/s / 10 s
   of the safety net were chosen after seeing sequence_3_12 and the 191 starts (largest early speed of a good run
   2.44 m/s). Both have a physical reason (walking speed of a head-worn
   device) and both sit well above anything measured, but no out-of-sample start exercises them: everything else
   that was run does not reach the changed code.

### 11.2 What happens in the first 4.5 s of sequence_3_12 (question 1)

[M] `out/jobs/sx_imu.py` (gyro / accelerometer per 0.25 s), images of the left SLAM camera at 0, 1, 2, 3, 4 s
(`out/jobs/sx_img/`, `srif-vrs dump-image`). Table: `out/jobs/sx_imu_3_12.txt`.

- **The wearer** walks, looking down at a phone and a watch held in both hands in front of the chest: the forearm,
  the hands and the phone fill the right third of every left-camera image of these seconds. The head turns hard for
  the first 3 s (mean |w| 1.0-2.2 rad/s, peaks 2.35) and is quiet from 3.0 to 4.5 s (mean |w| 0.14-0.6). The
  accelerometer sd per 0.25 s is 0.4-2.1 m/s2 (gait).
- **The attempts**:

| attempt (frames) | first frame | rule 1 decision | found speed (m/s) | tilt change (deg) | fit (sigma) | scale test | parallax | gmax (rad/s) |
|---|---|---|---|---|---|---|---|---|
| 0..10 | 0.0 s | refused (fit) | 2.52 | 4.9 | 5.28 | 1.013 | 0.085 | 1.55 |
| 0..15 | 0.0 s | refused (fit) | 1.03 | 6.7 | 7.67 | 1.168 | 0.083 | 2.35 |
| 10..20 | 1.0 s | refused (fit) | 0.34 | 2.1 | 9.38 | 1.019 | 0.093 | 2.35 |
| 10..25 | 1.0 s | refused (fit) | 0.40 | 0.1 | 7.44 | 1.126 | 0.120 | 2.35 |
| 20..30 | 2.0 s | refused (fit) | 4.24 | 14.0 | 5.98 | 1.008 | 0.185 | 1.15 |
| 20..35 | 2.0 s | refused (scale) | 4.00 | 9.0 | 4.08 | 1.001 | 0.290 | 1.15 |
| **30..40** | 3.0 s | refused (scale) | **0.58** | 0.4 | 2.79 | 1.025 | 0.105 | 0.51 |
| 30..45 | 3.0 s | **taken** (end of grace time) | 6.85 | 9.7 | 3.13 | 1.005 | 0.332 | 0.54 |

- **Why each attempt gives what it gives.** [M] The attempts from 0 and 1 s fail the fit test (frame 25: fit 7.4
  sigma): this is during the fast head turns. Over the start test the fit of attempts with a right velocity grows
  with the angular rate (`2An6`); the alignment has no row-time model (`obs_res_at` projects at the frame time), and
  a 9 ms readout at 2 rad/s is about 4 px across the image. But 7-9 sigma is far above what that test shows at this
  rate, so the row time is not all of it. [R] My reading: tracks on the wearer's own forearm, hands and phone,
  which move with the body and not with the world, add residuals that no velocity explains while the head turns
  relative to the body. I did not measure which tracks lie on the arm (too hard to do reliably from the normalized
  track coordinates without the fisheye model; not attempted). The attempts from 2.0 s and the second from 3.0 s
  land in the scale-tilt valley (scale test 1.001-1.008: the cost at 0.6 and 1.6 times the speed is within 1 %),
  with tilt changes of 9-14 deg: a tilt error of 10 deg is a fictitious horizontal acceleration of 1.7 m/s2, which
  over 1-1.5 s trades against the speed. Why the 16-frame window from 3.0 s went to 6.85 m/s while the 11-frame
  window from the same first frame found 0.58 m/s (both started their final Gauss-Newton from rest or the best grid
  candidate) I could not determine without per-track residuals of the two solutions; it is flagged in 11.5.

### 11.3 Measurements (question 3)

All with the frozen binary `out/jobs/sx_bin/v1`, old rule = `VIARULE=1`, new = `VIARULE=2`, same binary.

- **Equivalence with the merged code** [M]: v1 with `VIARULE=1` against `build/srif_u5`, 300 frames of R_01_easy,
  default (Aria profile) and `PROFILE=none`: trajectory, observation log and log lines identical
  (`out/jobs/sx_bitall_v1.txt`); with `VIARULE=2` on both binaries (u5 reads it as rule 1): identical too
  (`out/jobs/sx_plan1.txt.log`, lines `v1r2d`, `v1r2n`). The start test of v1 with `VIARULE=1` (Aria) is
  bit-identical to the stored `ST2An7` (the source of `srif_u5`): 191 of 191.
- **Start test, 191 starts, 230 frames** (`out/jobs/sx_st.sh`, tables `out/jobs/sx_res_{An,Ao,Sn,So}.txt`, start by
  start `out/jobs/sx_same_{A,S}.txt`):

| configuration | rule | ran away / slow | trajectories identical to the other rule | largest speed within 10 s of the first pose |
|---|---|---|---|---|
| Aria profile | 1 | 0 / 0 | 191 of 191 | 2.44 m/s |
| Aria profile | 2 | 0 / 0 | | 2.44 m/s |
| default (no profile) | 1 | 0 / 0 | 191 of 191 | 2.44 m/s |
| default (no profile) | 2 | 0 / 0 | | 2.44 m/s |

  The error measures of the study (velocity / tilt / displacement at 1-20 s, times to convergence) are therefore
  the same numbers under both rules (the result tables `sx_res_An` / `Ao`, `Sn` / `So`, `vAn` / `vAo` are
  identical line by line apart from the tag). Starts where rule 2's code ran but decided as rule 1 (only the
  reason in the log changes): an attempt above 3 m/s that the scale test refused anyway, now "refused (speed)":
  M115 and M027 (Aria), M027 (default); an attempt with a large tilt change and the scale not determined, now
  "refused (tilt change, scale not determined)": C03 and M075 (Aria), C14 and M075 (default). No start of the
  test reached the choice among earlier candidates at the end of the grace time.
- **The 18 set-1 true starts with the front end**, Aria profile (`sx_res_vA{n,o}.txt`, `sx_same_vA.txt`): 0 ran away
  under both rules; 18 of 18 identical.
- **Turn-test clips** R_12_10cp c5 and sequence_2_11 c4 (`sx_tt_{an,ao,pn,po}.txt`), Aria profile and start +
  calibration + row time: both clips run under both rules, trajectories identical (mean abs error with the Aria
  profile 0.240 deg).
- **Full length** (`out/jobs/sx_sets.sh`, `out/jobs/sx_pair.sh`; 2 x 2 threads; tags `SX1f`, `SX3f`, `SX12n`; the
  second sample `ROWCHUNKS=0`; comparison `out/jobs/sx_cmp.py`,
  tables `out/jobs/sx_cmp_set1.txt`, `out/jobs/sx_cmp_set3.txt`):

| recordings | samples | trajectories identical to the stored current default | result |
|---|---|---|---|
| set 1, all 20 (against `S1d` / `S1d2`) | 2 | 40 of 40 | unchanged |
| set 3 subset without sequence_3_12, 10 (against `S3d` / `S3d2`) | 2 | 20 of 20 | unchanged |
| sequence_3_12 | 2 | changed | diverged / diverged -> **runs / runs** |

  The delicate starts are among them, all identical: sequence_1_4 (accepted at frame 35 after refusals; the log
  says "refused (tilt change, scale not determined)" where rule 1 says "refused (scale not determined)"),
  sequence_1_15 (taken at the end of the grace time at frame 45: plausible, so rule 2 takes it too), sequence_3_18
  (accepted at frame 30 after four refusals), sequence_3_8 (accepted at frame 20 after two).
- **sequence_3_12 in detail** (`out/jobs/sx_one_sequence_3_12_*.done`, logs `out/srif/sequence_3_12_SX12*.log`):

| run | start | first pose | largest speed | result a / b |
|---|---|---|---|---|
| rule 1 (stored `S3d`) | 6.85 m/s taken at frame 45 | 4.8 s | 387 / 518 m/s | diverged / diverged |
| rule 2 (`SX12n`) | frame-40 candidate re-fitted on 16 frames (fit 4.05 sigma, parallax 0.10): 0.58 m/s, prior 0.29 along | 4.8 s | 1.82 m/s | **runs / runs** |
| rule 1 + `VIASN=10` (`SX12s`) | 6.85 m/s, 7.9 m/s after the first solve: restart at frame 45; accepted at frame 65, 0.76 m/s | 6.8 s | 1.82 m/s | runs / runs |

  With rule 2 the safety net would not act here (largest early speed 1.19 m/s).
- **What the scoring does with a restart** [R, from section 6 and the runs above]: the poses before the restart are
  not written; the official tool skips detections without a pose and counts pseudo-ground-truth keyframes in the
  gap as not recalled. On sequence_3_12 the restart delays the first pose from 4.8 to 6.8 s, and the run reaches the
  end as rule 2's does. A restart late in the 10 s window could delay the first pose to about 15 s; section 6 measured
  early control points only up to 5.3 s (on the training recordings one is seen that early, not only there):
  beyond that it was not measured.
- **Regression suite** [R]: `srif/regress.sh quick` runs R_01_easy (300 frames) through `srif/run.sh`; with
  `VIARULE=2` that run is bit-identical to `srif_u5` (above), so no stored reference changes if rule 2 becomes the
  default; `full` adds TUM-VI room1, whose true start is identical under both rules in the start test. Not run
  against `core_start`; nothing should need re-recording, and `VIASN` (if made a default) does not act on either.

### 11.4 Switches, files (question 4)

| switch | default | what |
|---|---|---|
| `VIARULE=2` | run.sh: 1 | rule 2 (11.1 item 2) on top of rule 1 |
| `VIAVMAX` | 3 m/s | largest first-frame speed an alignment may have (rule 2 only) |
| `VIASN` | 0 (off) | safety net: seconds after the filter's start during which a speed above `VIASNV` restarts the run from that frame; recommended 10 |
| `VIASNV`, `VIASNK` | 4 m/s, 2 | the safety net's speed and largest number of restarts (`VIASNN`: set by the program) |

Recommended defaults for `srif/run.sh`: `VIARULE=2 VIASN=10` (with `VIA=10 VIAT=5 VIAFIT=5` as now).

Files of `srif/core_start` that differ from `srif/core`: `Cargo.toml` (package `srif-start`, binary `srif_start`,
head comment); `src/start.rs` (`Brk::via`, block `if rule`: `rule2`, `speed_ok`, `plausible`, `take_last`, the carry
under rule 2, `via_pool`, the reasons "refused (speed)" and "refused (tilt change, scale not determined)", the
choice among earlier candidates at the end of the grace time; new function `via_fit_par`); `src/brk.rs` (field
`via_pool`); `src/main.rs` (`run_from`: the safety net, the variables `sn_*` and the block after the `via_rebase`
return); `README.md` (section "Start rule 2"). Workspace: `"core_start"` added to the members of `srif/Cargo.toml`.

### 11.5 Not determined, still unsafe, flags

- **Why the 16-frame attempt from 3.0 s found 6.85 m/s** while the 11-frame attempt from the same first frame found
  0.58 m/s: not determined (11.2). Rule 2 does not depend on knowing it, but the same valley can produce a
  plausible-looking wrong candidate below 3 m/s and below 6 deg; then rule 2 takes it as rule 1 would.
- **Tracks on the wearer's body** (arm, hands, phone) are not recognized by the alignment or the filter; that they
  cause the bad fits of the first 3 s is a reading from the images, not measured.
- **No row-time model in the alignment**: the fit grows with the angular rate (11.2); a fit threshold of 5 sigma
  refuses good candidates during fast head turns. Not changed.
- **Still unsafe**: when no plausible candidate exists at the end of the grace time and nothing was carried, the
  start falls back to zero velocity with a 1 m/s prior while the wearer may walk, which is the mechanism of the
  original runaways (section 3); the safety net catches it only if the speed goes above 4 m/s within 10 s. A
  longer grace time for violent motion was not built: on sequence_3_12 the plausible candidate came at 3-4 s, inside
  the present 5 s.
- **The pool re-evaluation keeps the earlier candidate's tilt** and only re-fits the distances on the longer window
  (it does not optimize again); its prior comes from its own (shorter) window's scale test.
- **One case**: rule 2's effect and the safety net's are each shown on sequence_3_12 only, two rounding samples
  each (the two samples of rule 2 differ by more than the usual rounding spread).
