# SRIF (bracket estimator): complete system, extrinsics model, and tests A to E

Report of 2026-11-22/23. Code: `experiments/msckf_curvature_cpp/causal/sliding_marg/real/` (called `R/` below),
estimator `R/brk.cpp` + `R/brk_photo.inc`; design notes and earlier results in `BRACKET.md`. Detailed sub-reports written
by sub-agents are in `R/report/` (`frontend.md`, `D_analysis.md` with its figures, `E_oracle_data.md`).

All numbers are the error per 5 s window in % with the ATE in metres in brackets, on the LaMAria recordings R_01..R_06,
one run each. On a fixed observation log the estimator is deterministic and insensitive to small perturbations (a
1e-7 change of the noise parameter changes nothing to three digits), so differences between rows on the same log are
exact for that log; the log itself is one sample.

## Summary

1. **The estimator is now a complete system**: its own photometric front end (a port of the one of `fast.cpp`) plus
   the corner tracks made from the images; no observation log of `fast.cpp` is involved (section 1).
2. **The full extrinsics model was the missing piece.** With the positions of the cameras in the body estimated next
   to their rotations, the mean error of the complete system over the six recordings goes from 0.89 % (ATE 0.38 m) to
   **0.48 % (0.22 m)**, and to 0.49 % (0.17 m) with seven keyframes. SLAM Dunk's offline batch: 0.61 % (0.26 m); its
   causal VIO 3.53 % (1.16 m); `fast.cpp` 1.05 % (0.43 m); our batch adjuster 0.33 % (0.18 m) (sections 1, 2).
3. **Why:** the distance between the two cameras is 0.3 to 1.5 % shorter than the factory value on these recordings
   (0.4 to 2 mm of 137.75 mm), by the batch's estimate and by the filter's. With rotations only, every stereo depth,
   and so the scale, was that much too long: the scale error that all configurations shared on R_02, R_04, R_06
   (sections 2, 6).
4. **A, mono smoke test:** with the right camera removed the plain filter is as good as or better than the stereo one
   with rotations only (R_02: ATE 0.13 m against 0.52 m), which is what pointed at the stereo extrinsics. Lifted
   points give no gain in mono either (0.68 against 0.69 %) (section 3).
5. **B, C, the scale under early linearization:** in the simulation with weak excitation, rows linearized at 0.5 s
   are biased in scale (their mean mismatch is +2 %); this, not the elimination through points, makes the filter
   three times worse and over-confident. Lifted rows through the inertial link remove it; rows on the logarithm of
   the inverse distance (new) halve it, and with a 2 s raw group reach the bundle adjustment. On LaMAria this effect
   is not the limiting one (sections 4, 5).
6. **D, R_04 and R_06:** the difference between the two configurations is a constant scale offset of 0.3 to 0.4 %,
   exact for the log, on top of the scale bias of item 3. With the camera positions estimated the bias goes and the
   ranking reverses: the host-relative, all-early configurations are then the best (sections 2, 6).
7. **E, oracles:** imposing the batch's extrinsics does not help (the batch splits them differently between
   extrinsics and intrinsics; the filter's own estimate is better than the imposed one); deciding the outliers with the
   batch trajectory gains little (section 7).

## 1. The complete system

**What it is.** `brk.cpp` no longer needs the observation logs of `fast.cpp`. `R/brk_photo.inc` is a port of the
photometric front end of `fast.cpp` (`photo_members.inc`) into the bracket estimator: points created on a grid in both
cameras with their templates, tracked into each new frame by patch alignment from the predicted projection (epipolar
search while the depth is unknown), observed in the other camera (stereo) and followed into it when they leave their
own. Depth initialisation, gating and strikes are the estimator's own. The corner tracks of the tracks file (made by
`klt_frontend.py` from the images, independent of `fast.cpp`) remain an input. Details, the options and what was left
out: `R/report/frontend.md`.

    ./build_brk.sh brk
    ./run_brk_fe.sh <tag> <seq> - BIN=./build/brk CAL=r0t0r1t1 POL=0 GATEMODE=1 GATE=3.5 GAPMAX=300 \
        HOST=1 EARLY=1 NKIMU=1 FEJ=1 MATSIG=.2 NKF=1 LAT=30 SEL=0

(`-` = no observation log: corner tracks plus its own photometric points; the observations it ends with are written
to `out/lamaria/<seq>_brk_<tag>.obs`.)

**Results** (one keyframe + 30 latents, every observation linearized at 0.5 s, first-estimate Jacobians, conservative
weights):

| | R_01 | R_02 | R_03 | R_04 | R_05 | R_06 | mean |
|---|---|---|---|---|---|---|---|
| own front end, rotations only (as before this round) | 0.50 (0.065) | 1.26 (0.510) | 0.53 (0.056) | 1.39 (0.740) | 0.60 (0.233) | 1.07 (0.703) | 0.89 (0.38) |
| own front end, camera positions and rotations, diagonal priors | 0.36 (0.079) | 0.51 (0.093) | 0.36 (0.053) | 0.50 (0.180) | 0.53 (0.211) | 0.64 (0.693) | 0.48 (0.22) |
| own front end, deformation prior left + tight prior right | 0.37 (0.073) | 0.60 (0.155) | 0.36 (0.054) | 0.51 (0.254) | 0.57 (0.213) | 0.66 (0.789) | 0.51 (0.26) |
| own front end, diagonal priors, Jacobians at current estimates | 0.40 (0.093) | 0.58 (0.102) | 0.38 (0.058) | 0.47 (0.235) | 0.59 (0.326) | 0.75 (1.103) | 0.53 (0.32) |
| own front end, diagonal priors, 7 keyframes, known (H1) | 0.36 (0.073) | 0.57 (0.132) | 0.35 (0.051) | 0.52 (0.153) | 0.54 (0.181) | 0.62 (0.422) | 0.49 (0.17) |
| fast.cpp's logs, rotations only | 0.52 (0.044) | 1.30 (0.518) | 0.53 (0.038) | 1.36 (0.738) | 0.69 (0.272) | 1.09 (0.704) | 0.92 (0.39) |
| fast.cpp's logs, positions and rotations, diagonal priors | 0.31 (0.048) | 0.58 (0.140) | 0.39 (0.033) | 0.48 (0.140) | 0.60 (0.232) | 0.74 (0.539) | 0.52 (0.19) |
| SLAM Dunk VIO (causal) | 3.35 (0.241) | 1.95 (0.479) | 2.17 (0.150) | 4.50 (1.996) | 3.66 (0.587) | 5.52 (3.479) | 3.53 (1.16) |
| fast.cpp, own tracker (XG1) | 0.67 (0.047) | 1.87 (0.829) | 0.59 (0.030) | 1.07 (0.602) | 0.89 (0.238) | 1.21 (0.861) | 1.05 (0.43) |
| SLAM Dunk batch (offline) | 0.38 (0.020) | 0.56 (0.110) | 0.28 (0.011) | 1.20 (0.791) | 0.54 (0.114) | 0.71 (0.515) | 0.61 (0.26) |
| our batch adjuster on fast.cpp | 0.22 (0.006) | 0.56 (0.210) | 0.16 (0.008) | 0.36 (0.196) | 0.33 (0.079) | 0.36 (0.595) | 0.33 (0.18) |

- With rotations only the own front end reproduces the log-based results (0.50 / 1.26 / 0.53 % against 0.52 / 1.30 /
  0.53 % on the easy recordings), with a somewhat higher ATE on R_01 and R_03.
- With the camera positions estimated the complete system is at 0.48 % (0.22 m) over the six recordings with one
  keyframe and 30 latents, and at 0.49 % (0.17 m) with seven keyframes (the H1 settings). Against SLAM Dunk's offline
  batch (0.61 %, 0.26 m) the first is better on the error per window on five of the six recordings (not R_03); on ATE
  the first is better on R_02 and R_04, the second on R_04 and R_06, and both are worse on R_01, R_03 and R_05, where
  the batch is at 1 to 11 cm. Against
  our own batch adjuster the factor is 1.5 on the error per window (it was 2.4 to 2.8) and 1.0 to 1.2 on ATE.
- Jacobians at the current estimates are not better with the own front end either (0.53 %, 0.32 m).
- Time, the machine otherwise idle (R_01, first 600 frames, one keyframe + 30 latents): 114 / 82 / 72 ms per frame on
  2 / 4 / 8 threads, for frames 100 ms apart; 59 % of it is the linearization of the solve, 10 % the front end.

**What the front end does not do** (from `frontend.md`):

- Points seen again after a long gap. The log-based runs get those re-observations from the landmark map of `fast.cpp`,
  and they also know from the log which points will return (the estimator keeps a lost point only if the log says it
  comes back: a use of the future that a live front end cannot make). The port's own re-acquisition (`REACQ`) is not a
  net gain and is off.
- The 2x2 photometric weights of `fast.cpp` (unit weights here).
- More observations are gated by the estimator (7 to 15 % against 4 to 7 % with the logs, which were gated once already).

## 2. The extrinsics model

**What was adopted from `fast.cpp`.** `CAL` now takes the blocks `r0 t0 r1 t1`: rotation and position of each camera
in the body (imu-right), `Rc = Rc0 exp(theta)`, `tc = tc0 + tau`, each with a factory prior and a random walk
(defaults as `fast.cpp`: 3.49 mrad and 0.4 mm; walks 3.16e-3 mrad and 1.75e-2 mm per sqrt(s)). `CALFEM<k>=<file>`
replaces prior and walk of camera k by full 6x6 covariances:

- `cal/fem_cam0.txt`: imu-right to camera-slam-left, across the bridge of the glasses: the six deformation modes of the
  frame from the beam model in `glasses_fem/` (rotation sigmas 7.4 / 1.3 / 1.3 mrad, position sigmas 0.11 / 0.35 /
  0.38 mm, correlated; walk 21 urad per sqrt(s) on the toe);
- `cal/fem_cam1.txt`: imu-right to camera-slam-right, on the same part as the IMU: 1 mrad and 0.1 mm, almost no walk.

In the estimator: the rows and the raw factors of an observation get the columns of the observing camera's position
and of the position of the host's camera (the origin of the point); the walk is a block per camera; a host change
carries the lever-arm term. Checked against finite differences (`CHK=1`: 3e-7). Not supported with lifted points.

**Results on the logs of `fast.cpp`** (same estimator settings as in section 1):

| | R_01 | R_02 | R_03 | R_04 | R_05 | R_06 | mean |
|---|---|---|---|---|---|---|---|
| rotations only, right camera tight (0.3 mrad) | 0.52 (0.044) | 1.30 (0.518) | 0.53 (0.038) | 1.36 (0.738) | 0.69 (0.272) | 1.09 (0.704) | 0.92 (0.39) |
| rotations only, both 3.49 mrad | 0.52 (0.044) | 1.30 (0.518) | 0.53 (0.038) | 1.36 (0.738) | 0.69 (0.272) | 1.09 (0.704) | 0.92 (0.39) |
| left camera: deformation prior; right camera at factory | 0.37 (0.026) | 0.72 (0.223) | 0.38 (0.035) | 0.63 (0.328) | 0.61 (0.233) | 0.94 (0.628) | 0.61 (0.25) |
| left: deformation prior; right: tight prior (1 mrad, 0.1 mm) | 0.40 (0.032) | 0.65 (0.194) | 0.39 (0.028) | 0.52 (0.275) | 0.61 (0.242) | 0.75 (0.649) | 0.55 (0.24) |
| both cameras: positions and rotations, diagonal priors | 0.31 (0.048) | 0.58 (0.140) | 0.39 (0.033) | 0.48 (0.140) | 0.60 (0.232) | 0.74 (0.539) | 0.52 (0.19) |
| no calibration (factory values) | 3.65 (0.278) | 7.96 (3.456) | 2.90 (0.202) | 6.29 (3.079) | 2.57 (1.024) | 4.46 (3.419) | 4.64 (1.91) |

**The same on the other configurations of the estimator:**

| | R_01 | R_02 | R_03 | R_04 | R_05 | R_06 | mean |
|---|---|---|---|---|---|---|---|
| N9 (world anchor, keyframes late, current Jacobians), rotations only | 0.53 (0.093) | 1.10 (0.468) | 0.54 (0.054) | 0.99 (0.572) | 0.77 (0.354) | 0.86 (0.732) | 0.80 (0.38) |
| N9, deformation + tight priors | 0.53 (0.067) | 0.61 (0.207) | 0.39 (0.052) | 0.54 (0.538) | 0.66 (0.324) | 0.56 (1.199) | 0.55 (0.40) |
| N9, diagonal priors | 0.62 (0.099) | 0.60 (0.121) | 0.39 (0.057) | 0.99 (0.709) | 0.79 (0.349) | 0.77 (1.233) | 0.69 (0.43) |
| H1 (7 keyframes, all early, FEJ), rotations only | 0.55 (0.046) | 1.26 (0.505) | 0.54 (0.051) | 1.37 (0.753) | 0.65 (0.276) | 1.03 (0.831) | 0.90 (0.41) |
| H1, deformation + tight priors | 0.39 (0.043) | 0.62 (0.171) | 0.38 (0.047) | 0.52 (0.268) | 0.60 (0.257) | 0.74 (0.602) | 0.54 (0.23) |
| H1, diagonal priors | 0.39 (0.044) | 0.54 (0.123) | 0.40 (0.042) | 0.48 (0.128) | 0.57 (0.245) | 0.69 (0.567) | 0.51 (0.19) |
| 1 keyframe + 30 latents, current Jacobians, diagonal priors | 0.30 (0.048) | 0.54 (0.071) | 0.40 (0.033) | 0.48 (0.184) | 0.57 (0.325) | 0.78 (0.939) | 0.51 (0.27) |
| 1 keyframe + 30 latents, FEJ, log-depth rows, diagonal priors | 0.34 (0.048) | 0.54 (0.119) | 0.38 (0.031) | 0.48 (0.146) | 0.61 (0.240) | 0.70 (0.558) | 0.51 (0.19) |

- **The positions matter, the form of the prior little.** Rotations only: 0.92 % (0.39 m). Left camera with the
  deformation prior and the right one at factory: 0.61 % (0.25 m). Both cameras: 0.55 % (0.24 m) with the deformation
  and tight priors, 0.52 % (0.19 m) with plain diagonal priors (0.4 mm, 3.49 mrad). One log per recording: the order of
  the last two is not established.
- **Across the configurations of the estimator** (second table): every host-relative one ends at 0.51 to 0.55 %
  (0.19 to 0.27 m), whatever the number of keyframes, the Jacobians or the form of the depth coordinate; the
  world-anchored N9, which was the best with rotations only, gains least (0.55 % with the deformation priors, 0.69 %
  with diagonal ones; ATE 0.40 to 0.43 m).
- **The tight prior of the right camera's rotation does nothing** (0.3 or 3.49 mrad: the same to three digits): the
  data fixes that rotation far below either.
- **What the filter finds** (`tools/baseline.py` on the state logs): the baseline is shorter than factory by
  1.00, 1.05, 0.05, 1.53, 0.53, 0.95 % on R_01..R_06 (deformation + tight priors); the batch says 0.64, 0.70, 0.34,
  0.62, 0.29, 1.03 %. Single parameters agree with the batch only to 1 to 2 mm and 1 to 3 mrad (`out/jobs/d5.sh`):
  the batch moves the principal points and the IMU model as well, the filter has only the extrinsics to move.
- The estimated positions leave the priors by many sigmas (0.4 to 3.8 mm against 0.1 to 0.4 mm), as `fast.cpp` showed
  with the same model (DATA.md): the priors of the deformation model are too tight for what the data asks, or the
  positions absorb something else (intrinsics, IMU lever arm). Open.
- Without any calibration (factory values) the filter is at 4.6 %.

## 3. Test A: mono-inertial smoke test, plain against lifted

The logs restricted to the left camera (`tools/obssubset.sh`: 41 to 45 % of the observations remain; the tracks were
made by a stereo-aided tracker, so this is a smoke test). Calibration `CAL=r0`.

| | R_01 | R_02 | R_03 | R_05 | mean |
|---|---|---|---|---|---|
| stereo, plain (1 keyframe + 30 latents, FEJ) | 0.52 (0.044) x0.995 | 1.30 (0.519) x0.988 | 0.53 (0.038) x1.004 | 0.69 (0.272) x0.998 | 0.76 (0.22) |
| mono, the same | 0.56 (0.030) x0.999 | 1.07 (0.127) x1.000 | 0.51 (0.036) x1.004 | 0.61 (0.271) x0.998 | 0.69 (0.12) |
| mono, plain, 7 keyframes, known | 0.57 (0.039) x0.999 | 1.25 (0.130) x0.998 | 0.54 (0.040) x1.004 | 0.62 (0.259) x0.999 | 0.74 (0.12) |
| mono, the best stereo configuration (N9: world anchor) | 0.86 (0.134) x1.007 | 1.69 (0.850) x1.020 | 0.78 (0.126) x1.007 | 0.68 (0.402) x0.999 | 1.00 (0.38) |
| mono, lifted (inertial-link rows), weights | 0.57 (0.063) x1.002 | 1.03 (0.167) x0.998 | 0.62 (0.051) x1.005 | 0.75 (0.511) x0.997 | 0.74 (0.20) |
| mono, lifted, weights + 30 latents | 0.60 (0.038) x0.998 | 1.06 (0.126) x1.000 | 0.49 (0.038) x1.003 | 0.57 (0.315) x0.998 | 0.68 (0.13) |
| mono, lifted, known + 30 latents | 0.49 (0.029) x0.999 | 1.13 (0.154) x0.998 | 0.51 (0.034) x1.003 | 0.60 (0.276) x0.999 | 0.68 (0.12) |
| mono, fast.cpp on the same observations | 0.84 (0.134) x0.999 | 0.94 (0.224) x1.003 | 0.59 (0.131) x1.002 | 0.98 (0.367) x0.997 | 0.84 (0.21) |
| stereo, fast.cpp on the same observations | 0.57 (0.074) x0.994 | 1.52 (0.653) x0.985 | 0.50 (0.073) x1.002 | 0.77 (0.335) x0.998 | 0.84 (0.28) |

(`x` = scale of the trajectory against ground truth.) The two other recordings, mono:

| | R_04 | R_06 | mean |
|---|---|---|---|
| stereo, plain (1 keyframe + 30 latents, FEJ) | 1.36 (0.737) x0.986 | 1.09 (0.702) x0.996 | 1.23 (0.72) |
| mono, the same | 1.12 (0.488) x0.991 | 1.01 (0.811) x0.995 | 1.06 (0.65) |
| mono, plain, 7 keyframes, known | 1.16 (0.492) x0.991 | 0.96 (0.920) x0.995 | 1.06 (0.71) |

Share of stereo (the right camera's observations kept for a fraction of the points):

| | R_01 | R_02 | mean |
|---|---|---|---|
| plain: mono | 0.56 (0.030) x0.999 | 1.07 (0.127) x1.000 | 0.82 (0.08) |
| plain: right camera for 25 % of the points | 0.58 (0.046) x0.995 | 1.15 (0.446) x0.990 | 0.86 (0.25) |
| plain: 50 % | 0.55 (0.045) x0.995 | 1.27 (0.511) x0.988 | 0.91 (0.28) |
| plain: all (stereo) | 0.52 (0.044) x0.995 | 1.30 (0.519) x0.988 | 0.91 (0.28) |
| lifted: mono | 0.49 (0.029) x0.999 | 1.13 (0.154) x0.998 | 0.81 (0.09) |
| lifted: 25 % | 0.65 (0.052) x0.994 | 1.19 (0.483) x0.989 | 0.92 (0.27) |
| lifted: 50 % | 0.61 (0.050) x0.994 | 1.30 (0.535) x0.987 | 0.96 (0.29) |
| lifted: all (stereo) | 0.56 (0.047) x0.995 | 1.37 (0.549) x0.987 | 0.97 (0.30) |

- **Plain against lifted, mono:** 0.69 % (0.12 m) plain, 0.68 % lifted with latents, 0.74 % lifted with weights alone.
  No benefit of lifting on real data without stereo either: the walking motion excites the scale enough that depths
  are mature at 0.5 s (the simulation needed five times less excitation to show the effect).
- **Mono against stereo, rotations only:** mono is as good on the error per window and twice as good on ATE over these
  four recordings (0.12 against 0.22 m); on R_02 the scale error vanishes (scale 1.000 against 0.988, ATE 0.127
  against 0.519 m), and it comes back as soon as a quarter of the points get their right-camera observations back
  (ATE 0.45 m). This is what located the problem in the stereo extrinsics. Over the six recordings mono gives 0.81 %
  (0.29 m) against 0.92 % (0.39 m); on R_04 mono keeps a scale error of 0.9 %, which the stereo filter with the camera
  positions estimated does not have (section 2).
- The world-anchored configuration (N9), best on stereo with rotations only, is the worst in mono (1.00 %): a frozen
  world anchor needs the depth to be known when the row is made.
- The plain filter in mono is better than `fast.cpp` on the same mono observations (0.69 % and 0.12 m against 0.84 %
  and 0.21 m).

## 4. Test B: the scale under early linearization

**The mechanism.** Vision alone does not see a change of scale (depths times s, displacements times s). A linearized
row keeps that invariance to first order only. Along a change of scale the derivative of a row written at the state
x0 and read at the state x is

    J_rho rho0 [ (t - t0) / t0  -  (rho - rho0) / rho0 ]

(t: displacement host to observer, rho: inverse distance): the relative change of the displacement since the
linearization minus the relative change of the inverse distance. A true observation gives zero there (but for the
lever arms of the cameras, i.e. the stereo baseline, which is the true scale information of vision). The row gives
`J_rho rho0` times a relative mismatch `a`: it says something about the scale that the observation does not.

**Three measures in the simulation** (`tools/brksimseeds.sh`, printed for every run):

1. *scale mismatch of the rows*: for every new row, `a` evaluated at the truth (the derivative of the row along the
   exact scale orbit of the true scene minus that of the observation, projected on the row's sensitivity to depth);
   reported as its information-weighted mean and spread. A common value of `a` is only the scale error of the
   estimate at the time; what biases the filter is a mean that the rows share for a reason other than the truth.
2. *scale error and its chi2*: the relative error of the speed along the true velocity, and its square over the
   variance the filter claims (1 if consistent).
3. position error and NEES as before.

Weak excitation (`EXCITE=3`), three cameras that share no point, 12 seeds:

| | position | NEES pos / att | scale rms | scale chi2 | row mismatch: mean | spread |
|---|---|---|---|---|---|---|
| full bundle adjustment | 0.098 m | 7.4 / 4.4 | 2.20 % | 5.4 | | |
| all frames kept 4 s, linearized late (exact eliminations) | 0.081 m | 5.1 / 3.7 | 1.87 % | 3.2 | -0.45 % | 5.0 % |
| all frames kept 4 s, linearized at 0.5 s (exact eliminations) | 0.291 m | 236 / 8 | 3.40 % | 144 | +1.53 % | 5.4 % |
| the same, first-estimate Jacobians | 0.238 m | 316 / 11 | 2.95 % | 154 | +6.5 % | 3.8 % |
| 7 keyframes, at 0.5 s, weights | 0.263 m | 169 / 7 | 3.19 % | 104 | +1.68 % | 3.1 % |
| 7 keyframes, at 0.5 s, known | 0.274 m | 205 / 8 | 3.26 % | 127 | +1.71 % | 3.1 % |
| 1 keyframe, at 0.5 s, weights | 0.273 m | 197 / 11 | 2.99 % | 90 | +2.14 % | 4.8 % |

- **Elimination through the points is not the cause.** With no approximate elimination at all (all frames kept 4 s)
  the loss is the same as with seven or one keyframe and either policy. Linearizing late in the same exact window is
  consistent.
- **What early linearization does is bias the rows' scale**: their mean mismatch is +1.5 to +2.1 % (late: -0.45 %),
  with a spread that is no larger than for late linearization. The rows of immature points do not just scatter, they
  lean one way (a row linearized at too large an inverse distance has the larger sensitivity, so it weighs more).
- The scale chi2 follows: 90 to 150 against 3 to 5.
- With strong excitation (`EXCITE=15`) all of these are equal: scale rms 0.14 %, chi2 1.0, mismatch mean within 0.08 %.

## 5. Test C: workarounds for early linearization

Same simulation, weak excitation, one keyframe, weights, Jacobians at the current estimates unless said:

| | position | NEES pos / att | scale rms | scale chi2 | row mismatch: mean | spread |
|---|---|---|---|---|---|---|
| none (as above) | 0.273 m | 197 / 11 | 2.99 % | 90 | +2.14 % | 4.8 % |
| C1: lifted points, rows through the inertial link (`LIFT=2`) | **0.073 m** | 3.1 / 2.5 | 1.71 % | 1.7 | 0.00 % | 0.26 % |
| C2: maturity on the marginal uncertainty of the depth (`MATMARG=1`), threshold 0.2 | 0.273 m | 197 / 11 | 2.99 % | 90 | +2.14 % | 4.8 % |
| C2: threshold 0.05 | 0.269 m | 189 / 11 | 2.96 % | 87 | +2.07 % | 4.8 % |
| C3: rows on the logarithm of the inverse distance (`LOGRHO=1`) | 0.150 m | 31 / 8 | 2.20 % | 18 | +0.74 % | 2.6 % |
| C3 with first-estimate Jacobians | 0.253 m | 170 / 24 | 2.93 % | 112 | +0.67 % | 2.0 % |
| C4: 10 newest frames raw (1 s) | 0.263 m | 199 / 8 | 2.88 % | 94 | +2.22 % | 4.2 % |
| C4: 20 newest frames raw (2 s) | 0.171 m | 57 / 14 | 2.44 % | 31 | +0.96 % | 2.4 % |
| C3 + C4: log-depth rows, 20 newest frames raw | 0.106 m | 14 / 14 | 2.15 % | 4.8 | +0.11 % | 1.3 % |

- **C1** removes the problem: the displacement enters the row as `rho x` (velocity, gravity, bias of the host), exact
  in the inverse distance. It needs Jacobians at the current estimates (with first-estimate Jacobians 0.22 m).
- **C2** does nothing at thresholds above the scale uncertainty itself: the marginal uncertainty of a depth is then
  the scale uncertainty, which stays at 2 to 3 %, so every point passes. A threshold below it holds everything back,
  which is late linearization.
- **C3** (new, 30 lines): written on `rho_lin log(rho / rho_lin)`, a change of scale is a shift of the point's
  coordinate whatever its depth, so the depth error at linearization drops out of the mismatch and only the
  displacement error is left. It halves the loss (0.27 to 0.15 m), costs nothing with strong excitation
  (0.0425 against 0.0423 m), and does not help with first-estimate Jacobians. The full version of this idea, one
  explicit log-scale state with points and displacements stored relative to it, was not built.
- **C4** needs 2 s to matter; with C3 it reaches the level of the full bundle adjustment.

On LaMAria none of this is the limiting effect: mono with plain rows is not worse than lifted (section 3), and
log-depth rows change nothing measurable (section 2, last row).

## 6. Test D: R_04 and R_06

Full analysis: `R/report/D_analysis.md` (sub-agent; figures `d_fig*.png`). In brief:

- **Repeats.** N9 0.991 / 0.995 / 0.993 %, H1 1.372 % three times on R_04: the difference is exact for this log.
- **The N9 to H1 difference is one constant: scale.** On R_04, H1 reports every 5 s displacement 0.42 % longer than N9
  (in 47 of 49 windows); with each run's own mean scale removed both give 0.44 to 0.45 %, as do 14 other configurations.
  94 to 98 % of the squared error of every configuration is along the displacement.
- **It is not specific to R_04 and R_06.** H1 minus N9 in scale is +0.28, +0.14, -0.01, +0.42, +0.26, +0.37 % for
  R_01..R_06. What is specific is that every causal configuration is already too long on R_04, R_06 and R_02, so the
  shift adds there, and too short on R_05, where it cancels.
- **Which setting carries it:** host-relative points alone or first-estimate Jacobians alone (+0.3 to +0.7 % on the
  medium recordings); early linearization adds nothing; the shift grows as near points disappear.
- **R_06** adds two things: frame-to-frame jumps of 3 to 10 cm in every first-estimate-Jacobian configuration, and
  300 to 345 s, where no point is nearer than 2 m and N9 runs 3 to 5 % short.
- **Landmarks are not it:** dropping points 3 s after their last observation changes nothing (0.992 against 1.372 %).

Follow-up runs (points dropped after 3 s; no calibration at all; N9 with host-relative points):

| | R_04 | R_05 | R_06 | mean |
|---|---|---|---|---|
| N9 | 0.99 (0.572) x0.992 | 0.77 (0.354) x0.999 | 0.86 (0.732) x1.001 | 0.87 (0.55) |
| N9, points dropped after 3 s | 0.99 (0.573) x0.992 |  | 0.86 (0.733) x1.001 | 0.93 (0.65) [2] |
| N9, host-relative points | 1.69 (0.904) x0.986 | 0.73 (0.515) x0.996 | 1.33 (2.299) x1.002 | 1.25 (1.24) |
| N9, no calibration | 6.43 (3.179) x0.948 | 2.59 (1.231) x0.975 | 4.33 (4.348) x0.984 | 4.45 (2.92) |
| N9, positions and rotations (diagonal) | 0.99 (0.709) x1.012 | 0.79 (0.349) x1.003 | 0.77 (1.233) x1.011 | 0.85 (0.76) |
| H1 | 1.37 (0.753) x0.985 | 0.65 (0.276) x0.998 | 1.03 (0.831) x0.994 | 1.02 (0.62) |
| H1, points dropped after 3 s | 1.37 (0.753) x0.985 |  | 1.03 (0.823) x0.994 | 1.20 (0.79) [2] |
| H1, no calibration | 6.32 (3.098) x0.942 | 2.58 (0.963) x0.977 | 4.31 (3.204) x0.973 | 4.40 (2.42) |
| H1, positions and rotations (diagonal) | 0.48 (0.128) x0.998 | 0.57 (0.245) x1.001 | 0.69 (0.567) x0.999 | 0.58 (0.31) |

- Host-relative points under N9's other settings (1.69 / 0.73 / 1.33 %) and the runs without any calibration (2.6 to
  6.4 %) show how much of the result on these recordings hangs on the calibration state.
- **With the camera positions estimated** the scale bias common to all configurations on R_04 and R_06 goes: it was
  the baseline (item 3 of the summary, section 2). The offset between the configurations does not vanish, it changes
  sign: the host-relative configuration H1 goes to 0.48 % on R_04, the world-anchored N9 stays at 0.99 % with diagonal
  priors (0.54 % with the deformation prior). N9 was the best with rotations only because its offset happened to
  oppose the bias.

## 7. Test E: oracle tests

Oracle data from the batch adjuster (run XB1), per frame, in `R/data/oracle/` (made by `out/jobs/e_oracle.py`;
`R/report/E_oracle_data.md` has formats, conversions and checks; the trajectories reproduce the adjuster's errors
exactly).

**Calibration from the batch** (`CALSET`; estimator settings of section 1 on the logs):

| | R_01 | R_02 | R_03 | R_04 | R_05 | R_06 | mean |
|---|---|---|---|---|---|---|---|
| rotations estimated (reference) | 0.52 (0.044) | 1.30 (0.518) | 0.53 (0.038) | 1.36 (0.738) | 0.69 (0.272) | 1.09 (0.704) | 0.92 (0.39) |
| positions and rotations estimated (reference) | 0.31 (0.048) | 0.58 (0.140) | 0.39 (0.033) | 0.48 (0.140) | 0.60 (0.232) | 0.74 (0.539) | 0.52 (0.19) |
| batch extrinsics imposed: its positions, rotations corrected for its intrinsics (exteff) | 0.30 (0.019) | 2.21 (0.939) | 2.27 (0.156) | 2.31 (1.142) | 0.81 (0.283) | 0.79 (0.745) | 1.45 (0.55) |
| batch extrinsics imposed as the batch has them (ext) | 0.77 (0.054) | 0.66 (0.117) | 0.77 (0.072) | 1.16 (0.638) | 0.95 (0.517) | 1.51 (1.649) | 0.97 (0.51) |
| batch values (exteff) as the prior mean, rotations estimated | 0.35 (0.023) | 1.03 (0.387) | 0.77 (0.056) | 0.76 (0.444) | 0.68 (0.283) | 0.81 (0.720) | 0.73 (0.32) |

**Outliers decided with the batch trajectory** (`GATEORACLE`: every point triangulated from all its observations with
the batch poses, observations beyond 3.5 sigma removed beforehand):

| | R_01 | R_02 | R_03 | R_04 | R_05 | R_06 | mean |
|---|---|---|---|---|---|---|---|
| own gating (reference) | 0.52 (0.044) | 1.30 (0.518) | 0.53 (0.038) | 1.36 (0.738) | 0.69 (0.272) | 1.09 (0.704) | 0.92 (0.39) |
| oracle gating + own gating | 0.54 (0.046) | 1.24 (0.495) | 0.44 (0.031) | 1.31 (0.716) | 0.62 (0.272) | 1.02 (0.655) | 0.86 (0.37) |
| oracle gating only | 0.55 (0.046) | 1.22 (0.482) | 0.40 (0.023) | 1.31 (0.712) | 0.71 (0.250) | 1.03 (0.671) | 0.87 (0.36) |
| oracle gating + batch extrinsics imposed (exteff) | 0.27 (0.014) | 2.07 (0.871) | 2.04 (0.134) | 2.24 (1.103) | 0.75 (0.263) | 0.72 (0.680) | 1.35 (0.51) |

- **Imposed batch extrinsics do not act as an oracle.** The batch's positions with its rotations as estimated give
  0.97 %. With the rotations corrected for the batch's change of intrinsics (`exteff`, what a model with factory
  intrinsics should use) 1.45 %: right on R_01 (0.30 %, the best run of that recording), wrong on R_02, R_03, R_04
  (2.2 %). As a prior mean with the rotations estimated 0.73 %. The filter's own estimate of positions and rotations
  (0.52 %) is better than anything imposed. The batch compensates part of its extrinsics with intrinsics (principal
  point up to 0.84 px, focal length, distortion) and with its IMU model, none of which the filter has.
- **Gating with the batch trajectory gains little:** 0.92 % (0.39 m) to 0.86 % (0.37 m) with rotations only; the outliers decided
  at 0.5 s are not a main loss. (It removes 6 % of the observations; the filter's own gate then finds almost none.)
- Sizes of what the batch estimates and the filter does not (from `E_oracle_data.md`): principal point up to 0.84 px,
  focal length 0.3 px, gyro scale 0.1 to 0.3 %, misalignment up to 2.3e-3, gyro timing up to 0.7 ms on R_05 / R_06.

The bias oracle stays parked, as decided on 21 November.

## 8. The gaps listed in the plan, now

| gap | now |
|---|---|
| sensor model: only two camera rotations | camera positions and rotations with the priors and walks of `fast.cpp`, deformation model included: done, and it was the largest gap (0.92 to 0.52 % on the logs). Not done: camera intrinsics, IMU scale and misalignment, time offsets (sizes in section 7) |
| scale on stereo data | explained (baseline 0.3 to 1.5 % shorter than factory) and removed by the above |
| irrevocable robust decisions at 0.5 s | measured with the batch trajectory as the judge: 0.06 % of 0.92 % |
| not a complete system | own front end: done. Not done: finding points again after a long gap (the port's attempt is not a gain), photometric weights |
| speed | 72 to 114 ms per frame alone (8 to 2 threads), frames 100 ms apart; not worked on |
| linearization of the scale at 0.5 s | not limiting on LaMAria; understood in the simulation, with two remedies (lifted rows, log-depth rows) |

What I would look at next, in this order: the remaining distance to our batch adjuster (0.48 against 0.33 %), where
R_06 is the largest term (0.62 to 0.64 % and 0.42 to 0.69 m; the analysis of section 6 points at the 45 s without near points and at
the jumps of the first-estimate-Jacobian configurations); camera intrinsics as states (the batch moves the principal
point by up to 0.84 px); and why the camera positions leave their priors.

## 9. Files

- `R/brk.cpp`, `R/brk_photo.inc`: the estimator and its front end; switches added in this round: `CAL=r0t0r1t1`,
  `CALFEM0/1`, `CALSET`, `STATELOG`, `GATEORACLE`, `LOGRHO`, `MATMARG`, `SIMSTEREO`, `PHOTO` and the front-end options.
- `R/run_brk_fe.sh` (complete system), `R/run_brk.sh` (on an observation log), `R/build_brk.sh`.
- `R/tools/`: `obssubset.sh` (mono and partial-stereo logs), `stereoshare.py`, `trackspan.py`, `statecmp.py` (states
  against the batch), `brksimseeds.sh` (simulation over seeds with the scale measures), `brkmd.py` and `mkreport.py`
  (the tables of this report).
- `R/report/`: the three sub-reports and the figures of D.
- Job files and outputs of every run named here: `R/out/jobs/` (b30 to b40, `simB.out`), `R/out/lamaria/<seq>_brk_<tag>.*`
  (not in the repository).
