# E: reference ("oracle") data from the batch adjustment, for tests of the causal estimator

2026-11-22. Six recordings: R_01_easy, R_02_easy, R_03_easy, R_04_medium, R_05_medium, R_06_medium.
Everything below is relative to `R` = `experiments/msckf_curvature_cpp/causal/sliding_marg/real` of this worktree.

## Summary

- Files are in `data/oracle/<seq>_{traj,ext,exteff,bias,biasframe,win}.txt`. All per-frame files have one row per
  frame of the estimator, in the same order and with the same times (row i = frame i of `brk real`; the batch
  covers every frame of all six recordings).
- Source for all six: the batch run **XB1** (`~/vio_ref/viba_ref/runs_ours/<seq>/XB1`, started from the `fast.cpp`
  run XB1). XB1 is the one whose errors DATA.md quotes and it exists for all six; `out/jobs/e_run.sh XG1` makes
  the same files from XG1.
- The oracle trajectories reproduce the adjuster's errors exactly (table in "Trajectory").
- **The batch's camera rotations cannot be injected as they are into an estimator that keeps the factory
  intrinsics.** The batch also moves the principal points (up to 0.84 px = 3.5 mrad), and it does not separate a
  rotation about camera x / y from a principal-point shift: four batch runs of one recording differ by 0.6-1.0 mrad
  in those components. `<seq>_ext.txt` holds the rotations as the batch estimated them; `<seq>_exteff.txt` holds
  the rotations a model with factory intrinsics needs (intrinsics change absorbed by a fit over the image). The
  second is the one that agrees with the estimator's own estimate and that is stable between batch runs
  (0.24 mrad). Use `_exteff` unless the estimator also takes the batch's intrinsics.
- Against the estimator's own final rotations (`brk` H1): with `_exteff`, rms over the six recordings 0.3-0.5 mrad
  in 4 of 6 components. Two exceptions, neither a sign or axis error: camera 0 about x on R_03 (2.8 mrad), and
  camera 1 about z in every recording (0.3-1.4 mrad, the estimator's 0.3 mrad prior on camera 1 holds it near zero).
- Biases: the batch has an IMU model with scale and misalignment matrices and time offsets, so "the bias on the
  estimator's samples" is not one number. `_bias.txt` is the bias-only equivalent per calibration window; it
  agrees with the estimator's own gyro bias to 0.02-0.18 mrad/s. `_biasframe.txt` is the exact per-frame
  correction (includes scale times rate, and timing).
- The oracle is consistent with gravity **9.81** (the adjuster's fixed value); `run_brk.sh` uses 9.806. This is
  4 mm/s2 of accelerometer bias along gravity (seen: the estimator's x bias is 3.7-4.5 mm/s2 below the oracle in
  all six). Run with `GRAVITY=9.81` when injecting oracle biases, velocities or poses.
- Nothing was impossible to produce. Not produced: uncertainties (the adjuster writes no covariance).

## Sources

| what | where |
|---|---|
| optimized keyframes (pose and velocity of Aria's device frame, world z up, gravity 0 0 -9.81) | `~/vio_ref/viba_ref/runs_ours/<seq>/XB1/open_loop_framerate_trajectory.csv` |
| calibration per keyframe (Aria online-calibration json) | `.../runs_ours/<seq>/XB1/online_calibration.jsonl` |
| factory calibration, raw IMU samples, frame times of the batch input | `~/vio_ref/viba_ref/in_ours/<seq>/XB1/` |
| the adjuster's own post-processed tables, used only as cross-checks | `~/vio_ref/viba_ref/out_ours/<seq>/XB1/{traj.txt,calib_vs_time.csv,eval.txt}` |
| the estimator's factory extrinsics (`E`, `E1`), initial pose (`I`), frame times and IMU packets | `data/lamaria/<seq>rawY2.txt` |
| the estimator's factory intrinsics | `~/data/lamaria/<seq>/raw/aria_cal.txt` |

All batch runs: `rc=0`. Scripts (all read-only outside `data/oracle`, `out/jobs`):

| script | does |
|---|---|
| `out/jobs/e_oracle.py <seq> [tag]` | the conversion and its checks, log in `out/jobs/e_oracle_<seq>.out` |
| `out/jobs/e_run.sh [tag]` | all six, then `rpetime.py` / `eval_traj.py` on the oracle trajectories (`out/jobs/e_eval.out`) |
| `out/jobs/e_cmp.py [estimator tag]` | camera rotations: estimator against batch, four batch runs (`e_cmp.out`) |
| `out/jobs/e_biascmp.py [estimator tag]` | estimator's bias states and first 5 s against the oracle (`e_biascmp.out`) |
| `out/jobs/e_zoh.py <seq>` | which reading of the gyro sample times the adjuster uses (`e_zoh.out`) |
| `out/jobs/e_tab.py` | the tables of this report from the `_win.txt` files (`e_tab.out`) |

## Files and formats

Times are seconds on the device clock, printed with 9 decimals (the estimator's own files print 12 significant
digits: match by row, or by time with a tolerance). Units: rad, m, m/s2, rad/s.

| file | columns |
|---|---|
| `<seq>_traj.txt` | `t px py pz qw qx qy qz vx vy vz bax bay baz bgx bgy bgz kf win 0 0`: the estimator's 21-column format. Pose of imu-right in the world, velocity in the world frame, biases as in `_bias.txt`. In place of the estimator's four bookkeeping columns: `kf` = 1 if the frame is a keyframe of the batch, `win` = its calibration window, two zeros |
| `<seq>_ext.txt` | `t th0x th0y th0z ta0x ta0y ta0z th1x th1y th1z ta1x ta1y ta1z`: `Rc_k = Rc0_k exp(th_k)`, `tc_k = tc0_k + ta_k`, as the batch estimated them |
| `<seq>_exteff.txt` | same columns; `th_k` is the rotation for a model with **factory intrinsics**; `ta_k` unchanged |
| `<seq>_bias.txt` | `t bax bay baz bgx bgy bgz`: measured = true + bias, on the estimator's samples; constant over a calibration window |
| `<seq>_biasframe.txt` | same columns: (mean of the estimator's samples over the interval ending at the frame) - (mean of the batch-compensated signal over the same interval). First row = the window value |
| `<seq>_win.txt` | one row per calibration window, 65 columns, described in its two header lines: window times and keyframe count, `th/ta`, `th_eff`, window biases, biases beside the batch's matrices, `df dcu dcv` of both cameras, pixel displacement of the intrinsics change, `dt_gyro dt_accel`, the gyro and accelerometer matrices `D` |

Rows / calibration windows / batch keyframes: R_01 1446 / 28 / 385, R_02 1483 / 29 / 407, R_03 1580 / 32 / 937,
R_04 2624 / 52 / 790, R_05 3077 / 61 / 1093, R_06 3901 / 76 / 1469.

The batch models every calibration quantity as **time-varying**: one value per window of about 4.8 s, tied to the
next by a random walk. The per-frame files repeat the value of the window of the latest keyframe at or before the
frame (a step at each window change). `_win.txt` has `t_mean`, the time the adjuster assigns to the window, for
anyone who prefers to interpolate.

## Conventions and conversions

**Body frame.** The adjuster's poses are of Aria's device frame (which is the left camera to 1 mrad / 0.6 mm), and
its camera extrinsics are `T_Device_Camera`. `T_Device_Imu` of imu-right is not a variable (it equals the factory
value to 4e-17 in every line). Converted with `T_A_B: x_A = R x_B + t`:

    T_world_imuR = T_world_device * T_device_imuR
    v_imuR       = v_device + R_world_device (omega_device x t_device_imuR)
    T_imuR_cam   = inverse(T_device_imuR) * T_device_cam          (this is the estimator's Rc, tc)
    th_k = log(Rc0_k' Rc_k)        ta_k = tc_k - tc0_k            (same as brk.cpp calDelta)

`Rc0`, `tc0` are the `E` / `E1` lines of the tracks file; they equal the factory json to 4e-13. imu-left takes no
part in XB1.

**Trajectory at non-keyframes.** The batch optimizes keyframes only (a quarter to a half of the frames). Between
keyframes the pose and velocity come from integrating the batch-compensated IMU from one keyframe to the next,
with the end mismatch spread linearly: the method of the adjuster's `postprocess.py`, here with velocity added.
End mismatch: position median 0.05-0.19 mm (max 2.5-11 mm, the 11 mm once in R_03), rotation median
0.05-0.15 mrad, velocity median 0.8-1.2 mm/s.

**World frame.** Moved by a rotation about the vertical and a translation, so that the first oracle pose has the
position (0) and the heading of the estimator's initial pose (`I` line). Tilt is left as the batch has it; it
differs from the estimator's initial attitude by 2.9-14 mrad. `p' = Rz(psi) p + t`:

| | psi deg | t m |
|---|---|---|
| R_01 | +0.1173 | -0.0266 -0.0090 -0.0089 |
| R_02 | -0.0103 | -0.2985 -0.3132 -0.0819 |
| R_03 | -0.0599 | +0.0078 -0.0077 +0.0141 |
| R_04 | +0.0304 | +0.1851 +0.7297 -0.0505 |
| R_05 | -0.2460 | +0.1400 +0.0440 -0.0284 |
| R_06 | -0.1450 | -0.7298 +0.8482 -0.0387 |

**IMU.** The adjuster's model is `true = S^-1 raw - b` on the unrectified samples, with a sample stamped `t`
referring to `t - dt`. The estimator's samples are factory-rectified, `m = M^-1 (raw - b_factory)`. Hence

    true = (I + D) m - b_fr        D = S^-1 M - I        b_fr = b - S^-1 b_factory
    bias-only equivalent of a window = m - true at the window's mean signal = -D mean(m) + b_fr      (_bias.txt)

`_bias.txt` is the `ba_eff / bg_eff` of `calib_vs_time.csv` (the quantity `tools/oraclebias.py` uses).

**Rotation for factory intrinsics (`_exteff`).** For each window and camera, the rotation `delta` (camera axes)
that minimizes `|pi_factory(exp(-delta) r) - pi_batch(r)|` over rays `r` uniform over the valid image (inside
640x480 and 330 px of the centre); then `Rc = Rc_batch exp(delta)`. To first order `delta_y = -dcu / f`,
`delta_x = +dcv / f`.

## Checks

**Conversion against the adjuster's own tables** (all six): dense trajectory against `out_ours/.../traj.txt`
5e-10 m, 1.8e-10 rad; rotations and positions against `calib_vs_time.csv` 7e-10 mrad, 5e-10 mm; biases 5e-12 m/s2,
5e-13 rad/s (its print precision). Frame times of the batch input equal those of the tracks file exactly.
`aria_cal.txt` equals the factory json to 3e-10.

**Trajectory.** `tools/rpetime.py pgt.txt 5 5 <traj> --summary` and `eval_traj.py`, as in `run_brk.sh`:

| | error per 5 s window | ATE se3 | adjuster's `eval.txt` / DATA.md |
|---|---|---|---|
| R_01 | 0.22 % (0.012 m) | 0.006 m | 0.22 % (0.006) |
| R_02 | 0.56 % (0.035 m) | 0.210 m | 0.56 % (0.210) |
| R_03 | 0.16 % (0.009 m) | 0.008 m | 0.16 % (0.008) |
| R_04 | 0.36 % (0.022 m) | 0.196 m | 0.36 % (0.196) |
| R_05 | 0.33 % (0.024 m) | 0.079 m | 0.33 % (0.079) |
| R_06 | 0.36 % (0.028 m) | 0.595 m | 0.36 % (0.595) |

Identical. Against the estimator's own trajectory (H1) over the first 5 s, in the moved world frame: position
within 3-10 mm, velocity within 5-11 mm/s rms (at 0.3-1.3 m/s): frame, heading and velocity convention are right.

**Sample timing.** `e_zoh.py` integrates the batch-compensated gyro between keyframes with the sample times moved
by a further shift. The rotation mismatch is smallest at shift 0 (R_02: 0.09 mrad, against 0.28 at +/-0.5 sample;
R_05: 0.14 against 0.56): the adjuster reads a sample as held over the millisecond **before** `t - dt`. This is
the reading used here.

**Camera rotations against the estimator's own** (`brk` H1, `CAL=r0r1 CALROT1=.3`, final value; batch = median
over windows; mrad, camera axes; `e_cmp.out` has every row):

| | estimator cam0 | batch `th` cam0 | batch `th_eff` cam0 | estimator cam1 | batch `th` cam1 | batch `th_eff` cam1 |
|---|---|---|---|---|---|---|
| R_01 | +0.90 +1.97 -2.97 | +2.15 +2.76 -3.32 | +1.71 +2.63 -3.31 | -0.61 -1.50 -0.50 | +0.43 +1.24 -1.92 | -0.12 -1.98 -1.92 |
| R_02 | +0.69 +2.14 -2.25 | +0.53 -0.14 -2.17 | +0.81 +2.15 -2.17 | -1.67 -1.37 -0.25 | -2.01 +0.47 -0.59 | -0.90 -1.14 -0.59 |
| R_03 | -2.93 +1.40 -1.56 | -0.52 +1.20 -1.63 | -0.16 +1.12 -1.63 | -0.04 -1.24 -0.46 | +1.57 +0.83 -1.03 | +0.59 -1.91 -1.04 |
| R_04 | +1.60 +1.93 -2.61 | +0.76 +3.71 -3.12 | +1.08 +2.98 -3.12 | -0.74 -1.80 -0.81 | -0.68 +1.77 -1.89 | -0.75 -1.95 -1.89 |
| R_05 | +1.72 +2.41 -3.30 | +1.73 +1.16 -3.11 | +2.44 +2.45 -3.11 | +0.51 -1.16 -0.43 | +0.77 +0.28 -1.27 | +0.63 -1.17 -1.27 |
| R_06 | +2.33 +1.88 -3.12 | +1.83 +0.80 -3.41 | +2.24 +2.15 -3.40 | -0.24 -1.68 -0.50 | -1.39 -0.99 -1.18 | +0.11 -1.84 -1.17 |

Estimator minus batch, over the six recordings (mrad, x y z):

| | cam0 rms | cam0 max | cam1 rms | cam1 max | stereo rotation rms | stereo max |
|---|---|---|---|---|---|---|
| batch `th` | 1.18 1.40 0.29 | 2.41 2.29 0.51 | 0.93 2.25 0.89 | 1.61 3.57 1.42 | 0.55 2.45 1.60 | 0.83 3.58 2.56 |
| batch `th_eff` | 1.23 0.53 0.29 | 2.77 1.05 0.51 | 0.48 0.36 0.89 | 0.77 0.67 1.42 | 0.98 0.23 0.63 | 2.12 0.41 0.93 |

(stereo rotation = camera 1 seen from camera 0, against factory, camera-0 axes.)

What the disagreements are:

- **y of both cameras, with `th`: up to 3.6 mrad. Not a sign or axis error: the principal point.** The batch moves
  `cu` by up to 0.84 px, and a rotation about camera y by `theta` shifts the image by `-f theta` (f = 241.5 px,
  so 1 px = 4.1 mrad). With the intrinsics change absorbed the y components agree to 0.36-0.53 mrad rms and the
  stereo y to 0.23 mrad. Signs and axes agree in every recording.
- The batch itself does not determine this split. Four batch runs of the same recording (XB1, XG1, XA1, started
  from SLAM Dunk) differ in `th` by 0.67 / 0.73 mrad (camera 0, x / y) and 1.01 / 0.58 mrad (camera 1), std over
  runs, rms over recordings; in `th_eff` by 0.24 / 0.25 and 0.23 / 0.25 mrad. Example, R_02 camera 0 about x:
  `th` = 0.53, 3.10, 0.22, 2.45; `th_eff` = 0.81, 0.80, 0.66, 0.97.
- **Camera 1 about z: the estimator is 0.3-1.4 mrad nearer to zero in all six** (-0.25 to -0.81 against -0.59 to
  -1.92). The batch value is steady over windows (peak-to-peak up to 0.12) and between batch runs (0.22). The
  estimator ran with a 0.3 mrad prior on camera 1 (`CALROT1=.3`), which I take to be the cause; not tested.
- **Camera 0 about x on R_03: estimator -2.93, batch `th_eff` -0.16** (the four batch runs: -0.16 to -0.39; the
  estimator over 78 runs with other settings: -2.8 to -3.4, 10th to 90th percentile). The other five recordings agree to 0.1-0.8 mrad
  with the same sign, so this is not a convention error. Unexplained. R_03 is also the only recording where the
  batch raises the focal lengths (+0.24, +0.16 px) and where rotation absorbs none of camera 0's intrinsics change
  (0.28 -> 0.27 px).
- DATA.md's left / right camera rotations from the batch started from SLAM Dunk (R_01: 1.5 0.7 -3.5 / -1.2 0.6
  -1.1; R_05: 2.8 0.4 -4.0 / -1.8 -1.5 -1.2) are reproduced by the same code on those runs (R_01: 1.48 0.65
  -3.51 / -1.20 0.63 -1.07; R_05: 2.76 0.41 -4.01 / -1.82 -1.55 -1.17).

`th_eff` depends a little on how the image is weighted in the fit: restricting it to 1.0 rad from the axis changes
it by up to 0.13 mrad. Over the windows of a recording `th_eff` x / y move by 0.2-1.0 mrad peak-to-peak, where
`th` moves by 0.01-0.2: the batch's distortion terms wander from window to window and the fit follows them.

**Biases against the estimator's own** (H1, mean after the first 60 s; `e_biascmp.out`):

| | ba estimator mm/s2 | ba oracle | bg estimator mrad/s | bg oracle |
|---|---|---|---|---|
| R_01 | -17.2 +7.8 -50.8 | -13.1 +17.0 -44.3 | +0.03 +2.30 +0.35 | +0.12 +2.44 +0.49 |
| R_02 | -15.2 +2.3 -35.1 | -11.5 +5.5 -41.2 | +0.37 +2.13 +0.29 | +0.36 +2.14 +0.36 |
| R_03 | -23.3 +8.7 -49.3 | -18.8 +13.7 -44.1 | -0.13 -0.63 -0.19 | -0.16 -0.75 -0.01 |
| R_04 | -15.8 +11.7 -45.8 | -11.9 +18.5 -43.9 | +0.42 +2.93 +0.42 | +0.44 +2.95 +0.42 |
| R_05 | -17.0 +10.5 -52.3 | -13.3 +16.0 -49.2 | +0.36 +2.25 +0.32 | +0.28 +2.21 +0.32 |
| R_06 | -16.3 +7.3 -51.4 | -12.4 +14.5 -49.1 | +0.50 +2.84 +0.42 | +0.49 +2.86 +0.40 |

Gyro: within 0.18 mrad/s, sign and axes right. Accelerometer: x lower by 3.7-4.5 mm/s2 in all six, which is the
gravity constant (9.806 against 9.81, gravity is on body x); y lower by 3-9 mm/s2, z within 7 mm/s2.

## Size and time variation, per recording

Median over the calibration windows, peak-to-peak over them in brackets (`e_tab.out`).

**Camera extrinsics against factory** (rotation mrad, camera axes; position mm, body axes):

| | cam0 th | cam0 th_eff | cam0 ta | cam1 th | cam1 th_eff | cam1 ta |
|---|---|---|---|---|---|---|
| R_01 | +2.15 +2.76 -3.32 [0.01 0.01 0.10] | +1.71 +2.63 -3.31 [0.24 0.30 0.10] | +0.64 +0.07 +0.32 [0.06 0.23 0.11] | +0.43 +1.24 -1.92 [0.01 0.06 0.02] | -0.12 -1.98 -1.92 [0.27 0.47 0.02] | +0.65 -0.43 +1.22 [0.06 0.17 0.27] |
| R_02 | +0.53 -0.14 -2.17 [0.01 0.03 0.01] | +0.81 +2.15 -2.17 [0.39 0.23 0.01] | -0.23 -0.37 +0.37 [0.12 0.22 0.14] | -2.01 +0.47 -0.59 [0.01 0.01 0.01] | -0.90 -1.14 -0.59 [0.25 0.16 0.01] | +0.35 -1.07 +0.91 [0.12 0.24 0.07] |
| R_03 | -0.52 +1.20 -1.63 [0.08 0.02 0.10] | -0.16 +1.12 -1.63 [0.59 0.31 0.09] | +1.36 +0.81 +0.78 [0.26 0.38 0.24] | +1.57 +0.83 -1.03 [0.08 0.02 0.02] | +0.59 -1.91 -1.04 [0.46 0.28 0.02] | +1.86 +0.53 +1.07 [0.11 0.26 0.45] |
| R_04 | +0.76 +3.71 -3.12 [0.11 0.04 0.11] | +1.08 +2.98 -3.12 [0.46 0.24 0.12] | +0.46 -0.86 +0.03 [0.16 0.29 0.14] | -0.68 +1.77 -1.89 [0.09 0.06 0.01] | -0.75 -1.95 -1.89 [0.60 0.32 0.01] | +1.05 -1.29 +0.71 [0.18 0.37 0.36] |
| R_05 | +1.73 +1.16 -3.11 [0.07 0.09 0.11] | +2.44 +2.45 -3.11 [0.58 0.75 0.11] | +2.56 -0.29 +0.35 [0.54 0.25 0.48] | +0.77 +0.28 -1.27 [0.06 0.08 0.11] | +0.63 -1.17 -1.27 [0.87 0.94 0.12] | +2.41 -1.15 -0.07 [0.66 0.47 0.59] |
| R_06 | +1.83 +0.80 -3.41 [0.21 0.06 0.12] | +2.24 +2.15 -3.40 [0.75 0.50 0.13] | +1.48 -0.05 +0.72 [0.44 0.31 0.91] | -1.39 -0.99 -1.18 [0.10 0.06 0.12] | +0.11 -1.84 -1.17 [0.98 0.70 0.12] | +1.77 -1.73 +0.81 [0.44 0.50 0.53] |

Rotations of 1-3.7 mrad, almost constant in time (the batch's own `th` moves by at most 0.2 mrad over a
recording). Positions 0.1-2.6 mm with 0.1-0.9 mm of movement; DATA.md lists camera positions among the quantities
the batch determines weakly.

**Biases, bias-only equivalent** (`_bias.txt`):

| | ba first window, mm/s2 | ba median [p-p] | ba last | bg first, mrad/s | bg median [p-p] | bg last |
|---|---|---|---|---|---|---|
| R_01 | -11.1 +13.6 -31.7 | -12.5 +16.7 -42.2 [3.2 4.8 18.8] | -13.5 +16.0 -45.6 | +0.60 +3.33 +0.38 | +0.19 +2.62 +0.53 [3.31 1.75 1.52] | +1.32 +2.03 -0.30 |
| R_02 | -11.7 +4.2 -35.5 | -11.4 +5.2 -40.8 [1.9 3.0 7.2] | -11.6 +4.8 -41.9 | +0.13 +2.82 +0.32 | +0.38 +2.20 +0.33 [0.74 1.27 0.48] | +0.43 +2.21 +0.23 |
| R_03 | -14.5 +7.2 -27.8 | -18.3 +11.8 -40.3 [5.4 10.9 22.6] | -19.9 +14.3 -48.4 | +0.02 +0.72 +0.07 | -0.13 -0.59 -0.01 [0.42 1.85 0.73] | -0.22 -1.10 -0.05 |
| R_04 | -10.7 +16.2 -33.7 | -11.7 +18.8 -43.6 [2.2 10.6 13.1] | -12.1 +18.8 -46.0 | +0.39 +4.35 +0.64 | +0.42 +3.01 +0.44 [1.84 2.21 0.75] | -0.40 +3.10 +0.86 |
| R_05 | -13.6 +11.3 -35.8 | -13.3 +16.0 -48.9 [2.0 7.2 16.5] | -13.1 +16.6 -51.9 | +0.66 +2.71 +0.14 | +0.26 +2.24 +0.32 [1.40 0.96 0.79] | +0.26 +2.22 +0.39 |
| R_06 | -11.3 +7.7 -31.0 | -12.3 +14.5 -50.4 [4.3 8.3 22.0] | -12.1 +16.0 -51.9 | +0.15 +4.24 +0.56 | +0.45 +2.86 +0.40 [3.24 2.26 1.10] | -0.37 +2.94 +0.39 |

Accelerometer z falls by 7-22 mm/s2 and gyro y by 0.6-1.8 mrad/s from the first window to the end: the warm-up
DATA.md describes. Part of the window-to-window movement of the gyro values is not bias: it is the matrix `D`
(0.1-0.3 %) times the mean rate of the window. The bias beside the batch's matrices moves less:

| | ba_fr mm/s2, median [p-p] | bg_fr mrad/s, median [p-p] |
|---|---|---|
| R_01 | +6.2 +13.2 -46.2 [1.5 4.3 14.1] | +0.41 +2.40 +0.37 [0.11 1.07 0.15] |
| R_02 | -10.8 +5.5 -42.9 [0.4 0.7 3.9] | +0.40 +2.16 +0.34 [0.09 0.70 0.11] |
| R_03 | -17.2 +8.0 -41.9 [2.7 7.5 20.3] | -0.14 -0.65 -0.00 [0.23 1.80 0.14] |
| R_04 | -11.8 +18.2 -42.4 [1.2 3.1 11.9] | +0.48 +2.90 +0.40 [0.24 1.52 0.25] |
| R_05 | +0.8 +15.5 -48.7 [0.5 4.3 15.4] | +0.27 +2.25 +0.34 [0.16 0.39 0.10] |
| R_06 | -9.5 +14.5 -49.4 [0.9 8.5 20.2] | +0.53 +2.80 +0.39 [0.26 1.15 0.29] |

**What a bias cannot represent**: frame-level correction (`_biasframe.txt`) minus the window bias, over the frames:

| | acc rms mm/s2 | acc max | gyro rms mrad/s | gyro max |
|---|---|---|---|---|
| R_01 | 5.8 4.2 4.0 | 35 23 19 | 1.40 1.40 1.43 | 6.8 7.0 6.3 |
| R_02 | 6.0 3.5 3.2 | 27 17 13 | 0.85 0.95 0.56 | 5.2 8.5 3.3 |
| R_03 | 4.7 4.7 2.4 | 23 20 11 | 0.34 0.52 0.56 | 2.0 2.6 2.7 |
| R_04 | 10.1 6.7 4.7 | 47 29 22 | 1.49 1.22 0.74 | 7.6 6.0 4.9 |
| R_05 | 9.4 5.7 4.1 | 48 28 23 | 3.82 5.05 4.62 | 23.9 29.3 24.8 |
| R_06 | 10.3 5.8 4.9 | 69 41 27 | 3.61 4.52 3.21 | 16.7 21.8 15.6 |

On the gyro this is as large as the bias itself (0.3-5 mrad/s rms against a bias of 2-3 mrad/s). Its mean over a
recording is zero to 0.002 mrad/s, 0.014 mm/s2.

## Other quantities the batch estimates (not converted; all in `_win.txt`)

**Camera intrinsics** (estimate - factory; median [peak-to-peak]; the last column of each camera is the rms pixel
displacement of the whole intrinsics change over the image, as it is -> after the equivalent rotation):

| | cam0 df dcu dcv px | cam0 rms px | cam1 df dcu dcv px | cam1 rms px |
|---|---|---|---|---|
| R_01 | -0.12 +0.07 -0.10 [0.02 0.00 0.00] | 0.12 -> 0.08 | -0.23 +0.72 -0.13 [0.02 0.02 0.00] | 0.73 -> 0.12 |
| R_02 | -0.09 -0.49 +0.09 [0.00 0.01 0.00] | 0.52 -> 0.10 | -0.26 +0.35 +0.26 [0.01 0.01 0.00] | 0.45 -> 0.17 |
| R_03 | +0.24 +0.09 +0.08 [0.05 0.01 0.03] | 0.28 -> 0.27 | +0.16 +0.67 -0.22 [0.05 0.01 0.04] | 0.67 -> 0.24 |
| R_04 | -0.30 +0.21 +0.10 [0.05 0.02 0.04] | 0.26 -> 0.19 | -0.33 +0.84 -0.01 [0.06 0.03 0.04] | 0.85 -> 0.20 |
| R_05 | -0.06 -0.30 +0.16 [0.04 0.04 0.03] | 0.35 -> 0.13 | -0.14 +0.31 -0.09 [0.04 0.04 0.02] | 0.35 -> 0.14 |
| R_06 | -0.14 -0.32 +0.07 [0.05 0.03 0.09] | 0.33 -> 0.09 | -0.22 +0.13 +0.32 [0.06 0.02 0.04] | 0.39 -> 0.14 |

After the rotation of `_exteff`, 0.08-0.27 px rms (medians; up to 0.34 px in single windows, up to about 0.85 px at
single image positions) of intrinsics change is left: focal length and the distortion terms (all twelve move, by
up to 4.0e-3; `e_oracle_<seq>.out`). For
comparison, the estimator's pixel sigma is 0.3 px.

**IMU matrices and time offsets** (`D` in 1e-3; `dt` in ms, factory 4.146 / 3.121):

| | gyro D diag | gyro largest off-diag | acc D diag | acc D xy xz yz | dt_gyro dt_accel |
|---|---|---|---|---|---|
| R_01 | -2.31 -2.76 -1.30 [0.30 0.02 0.04] | 1.18 | -1.86 +2.04 -3.07 [0.14 0.05 0.28] | -0.36 +0.33 -1.56 | 3.92 2.42 [0.15 0.16] |
| R_02 | -1.84 -3.30 -1.78 [0.06 0.02 0.00] | 2.34 | -0.11 +1.00 -2.04 [0.04 0.02 0.09] | +0.94 +0.20 +0.67 | 3.62 2.34 [0.06 0.08] |
| R_03 | -0.11 -1.27 -0.40 [0.57 0.04 0.16] | 1.30 | -0.10 +3.20 -0.75 [0.26 0.08 0.42] | +0.25 +0.16 -1.30 | 3.67 2.39 [0.07 0.09] |
| R_04 | -2.20 -2.81 -1.43 [0.94 0.19 0.20] | 1.39 | +0.13 +3.28 +0.85 [0.12 0.04 0.22] | -0.79 +0.42 +1.11 | 3.67 2.24 [0.06 0.06] |
| R_05 | -1.56 -2.21 -1.19 [0.28 0.08 0.23] | 1.11 | -1.38 +0.84 +0.16 [0.05 0.03 0.55] | -0.19 +0.46 +0.24 | 4.34 2.92 [0.92 0.89] |
| R_06 | -2.09 -2.51 -1.64 [1.03 0.71 0.18] | 0.77 | -0.17 -0.43 +0.60 [0.25 0.20 0.51] | +0.35 +0.95 -0.13 | 4.15 2.77 [0.82 0.89] |

- Gyro: the factory-rectified rate is 0.1-0.3 % high on every axis in five recordings (R_03: 0.01-0.13 %), with
  misalignments up to 2.3e-3. The accelerometer matrix is not consistent between recordings (diagonal -3.1 to
  +3.3e-3); DATA.md lists it as weakly determined.
- **Time offsets, in the estimator's terms.** The estimator's converter takes a sample as the value at
  `stamp - factory dt` and interpolates linearly; the adjuster holds it over the millisecond before `stamp - dt`,
  i.e. centred half a sample earlier. So the estimator's samples are early against the batch's reading by
  `factory dt - dt - 0.5 ms`. Median per recording, gyro / accelerometer, ms: R_01 -0.28 / +0.20, R_02 +0.03 /
  +0.28, R_03 -0.03 / +0.23, R_04 -0.03 / +0.38, R_05 -0.69 / -0.30, R_06 -0.50 / -0.15. Most of the apparent
  0.5 ms gyro difference from factory in R_02-R_04 is this half sample. In R_05 the offset drifts through the
  recording (gyro -0.29 to -1.13 ms), in R_06 it moves by 0.8 ms; DATA.md lists the reference time offset as
  weakly determined. The accelerometer-minus-gyro offset is steadier: -1.27 to -1.54 ms (medians), against -1.02 factory.
- The batch has no other states: no camera time offset or readout time, no gravity state (fixed 9.81), imu-left
  not included.

## Caveats

- The oracle is a batch estimate, not ground truth: 0.16-0.56 % per 5 s window against the pseudo ground truth,
  ATE up to 0.6 m (R_06). The adjuster's result depends on the trajectory it starts from (DATA.md).
- Non-keyframe poses are IMU-integrated, not optimized (mismatch figures above).
- Calibration quantities are steps per 4.8 s window, not smooth curves. A window boundary is assigned to frames by
  "latest keyframe at or before"; for IMU quantities the adjuster applies a window's values to the interval that
  starts at the keyframe, so the per-frame bias files may be one frame off at a boundary.
- `_ext.txt` rotations about camera x / y are meaningful only together with the batch's intrinsics.
- Camera positions, accelerometer scale, principal points and the reference time offset are weakly determined
  even in batch.
- Gravity 9.81 against the estimator's 9.806 (see Summary).
- The estimator values used for the plausibility checks are those of one configuration (H1, observation set XGA1),
  and its camera 1 has a 0.3 mrad prior.
