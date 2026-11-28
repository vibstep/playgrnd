# The bracket estimator (`brk.cpp`)

Started 2026-11-22, on branch `worktree-srif-bracket`. Source:
`experiments/msckf_curvature_cpp/causal/sliding_marg/real/brk.cpp`. It is a separate program from `fast.cpp`
(`FILTER.md`); it shares the data model, the IMU integration and the camera models. Design notes it follows:
`sparse_pts/Sparse_Point_Decoupling.md`, its review and `Weighted_Point_Marginalization_Recipe.md`.

Status: an experiment. It runs on a **fixed observation set** logged by `fast.cpp` (it has no tracker of its own),
so the two estimators can be compared on identical observations.

**Later work (2026-11-22/23): the estimator as a complete system with its own front end, the full extrinsics model,
and the tests of scale, mono, R_04/R_06 and oracles are in `SRIF_REPORT.md`. With the camera positions estimated the
results below improve from about 0.9 % to about 0.5 %.**

## What it is

A fixed-lag smoother whose prior is a square-root information factor with decoupled ("SCHUR") points, and in which
every measurement is linearized once, as late as possible.

- **Window.** At most `NKF` keyframes (7) plus the newest `NR` frames (5). All are variables of one bundle
  adjustment, solved at every frame.
- **Raw factors.** Every observation and every inertial factor starts as a raw factor, relinearized at each
  iteration.
- **Linear block.** Dense variables `[calibration | latents | frames (15 each)]` with rows `Rx d = dx`, plus one
  small block per point, rows `R_kk dp + C_k d = d_k`: a point is coupled to the dense variables, never to another
  point. `d` and `dp` are (current value - linearization point). The block is a factor of the same bundle adjustment;
  the frames and points in it stay variables.
- **When a measurement is linearized.** An observation becomes rows when a frame that holds it is eliminated: all
  the observations of that point in the frames older than the newest `NR` (`INGALL=1`), or only those of the leaving
  frame (`INGALL=0`). The point then goes on as a SCHUR point; what is left of the rows after eliminating the point
  goes to the dense block. An inertial factor becomes rows when one of its two frames is eliminated.
- **Linearization points.** A frame gets one when it leaves the newest `NR`, a point at its first rows. Jacobians are
  taken there, residuals at the current estimates (`FEJ=1`).
- **Keyframes.** The oldest is eliminated when there are more than `NKF`: its inertial factor to the next frame is
  linearized, then its 15 scalars are eliminated one by one (velocity and biases first, exactly), or become latents
  (`LAT=r`), of which the `r` that couple most to the points are kept.
- **Non-keyframes**, when one leaves the newest `NR`:
  - `NKIMU=1`: its observations of mature points are linearized, its two inertial factors too, and its 15 scalars
    are eliminated like a keyframe's. Every observation is then used. Best so far.
  - `DROPNK=1`: dropped with its observations, IMU samples merged (what `fast.cpp` does).
  - default: pose eliminated from its visual rows alone, inertial factors merged into one raw factor. Worse than
    dropping.
- **Elimination of a dense scalar that points depend on** (`POL`):
  - `0`: a copy of its row scaled by `sqrt(1/n)` is rotated through each of the `n` coupled points (the recipe;
    conservative); `3`: weights proportional to the coupling (conservative);
  - `1`: full copies (the unweighted note; over-confident);
  - `2`: the scalar is taken as known given the rest of the dense block (what `fast.cpp` does with its dropped
    directions; most over-confident, most accurate so far).
- **Points.** Three parameters, non-lifted: bearing (2) and inverse distance from a frozen world anchor (the camera
  that saw the point first, at its estimate of that moment). A point that is not seen for up to `GAPMAX` frames keeps
  its block and is matched again by its track id.
- **Calibration.** Camera rotations (`CAL=r0r1`) with a factory prior and a random walk (`CALROTRW`).
- **Solver.** Gauss-Newton with the points eliminated; damping only after a refused step and only on the frames not
  yet in the block. Householder transformations throughout (Givens rotations would give the same factors).

## Checks

- `brk selftest`: the elimination against dense algebra. Weighted copies keep the mean and give a covariance not
  below the exact one; full copies give an indefinite difference; `POL=2` gives a covariance not above the exact one.
- `tools/brksim.sh`: simulated sequence against the full bundle adjustment of the same data, with NEES.
- `run_fix.sh`: `fast.cpp` on the same fixed observations (written as a tracks file by `brk dump`).

## What was learned on the way

1. **Linearizing each observation when its frame is 5 frames old does not work.** Simulation: NEES 60 against 3,
   error 1.8 times the bundle adjustment's; LaMAria: 2 to 4 times the error of `fast.cpp`. Linearizing per point,
   when a keyframe holding it leaves, removes this (simulation, keyframes only: error 0.070 m against 0.059 m,
   NEES 2.5 to 2.9).
2. **Where the Jacobians are taken.** With the first, per-frame schedule, Jacobians at the current estimates diverged
   in the simulation and first-estimate Jacobians were needed. With the per-point schedule the two are equal in the
   simulation (keyframes only: 0.070 m, NEES 2.5 to 3.0 either way), and on LaMAria the current estimates are better:
   `FEJ=0 RELIN=2` (every frame of the block re-centred on its current estimate before new rows are made) takes R_02,
   keyframes only, from 2.03 to 1.66 %. A longer keyframe window does the same (20 keyframes: 1.59 %): on that
   recording what counts is how late, and how well, the rows are linearized.
3. **A damping scaled by each variable's own stiffness stalls the solve** along the weak collective directions
   (scale, drift of the whole window); the reference bundle adjustment itself was erratic until this was removed.
4. **The camera rotations need their random walk.** Held constant over a recording they cost 0.1 to 0.3 % per 5 s
   (R_03: 0.87 to 0.62 %).
5. **Non-keyframe observations are worth 10 to 25 %** when the non-keyframe is eliminated with its inertial factors
   (R_02: 2.03 to 1.50 %, R_05: 1.16 to 0.86 %), and they hurt when its pose is eliminated from vision alone.
6. **Conservative weights are lossy here.** With several hundred points sharing a scalar, each keeps a fraction
   `w/(w+s)` of what it knew along it; `POL=2` is more accurate and over-confident.
7. **Latents change nothing measurable** on these recordings, here or in `fast.cpp` (0 / 30 / 60 latents on the same
   observations: 0.58 / 0.57 / 0.56 % on R_01).
8. **Keeping points through long gaps is cheap with this point type** and worth as much as the landmark map of
   `fast.cpp` on R_01 (ATE 0.067 to 0.046 m with `GAPMAX=300`).

## Results

Error per 5 s window (ATE), one run each (run-to-run spread of `fast.cpp` is about 0.1 to 0.15 % on one recording).
All bracket runs use the observation logs of the `fast.cpp` XG1 run (all frames, `OBSLOGALL=1`), with unit weights.

| | bracket N8 | `fast.cpp`, same observations | `fast.cpp` XG1 (own tracker, map) | batch on the XG1 keyframe observations |
|---|---|---|---|---|
| R_01 | 0.50 % (0.043 m) | 0.57 % (0.074 m) | 0.67 % (0.047 m) | 0.23 % (0.006 m) |
| R_02 | 1.34 % (0.559 m) | 1.52 % (0.653 m) | 1.87 % (0.829 m) | 0.62 % (0.231 m) |
| R_03 | 0.60 % (0.049 m) | 0.50 % (0.073 m) | 0.59 % (0.030 m) | 0.17 % (0.008 m) |
| R_04 | 1.12 % (0.626 m) | 1.35 % (0.739 m) | 1.07 % (0.602 m) | 0.35 % (0.146 m) |
| R_05 | 0.69 % (0.292 m) | 0.77 % (0.335 m) | 0.89 % (0.238 m) | 0.34 % (0.077 m) |
| R_06 | 0.79 % (0.820 m) | 1.18 % (0.779 m) | 1.21 % (0.861 m) | 0.34 % (0.512 m) |
| mean | 0.84 % (0.40 m) | 0.98 % (0.44 m) | 1.05 % (0.43 m) | 0.34 % (0.16 m) |

N8 = `CAL=r0r1 CALROT1=.3 POL=2 GATEMODE=1 GATE=3.5 NKIMU=1 GAPMAX=300 FEJ=0 RELIN=2` (7 keyframes + 5 newest
frames). "Same observations" = `run_fix.sh` (tag F1: `lift@r30`, window 10, `PHOTO=0`, no landmark map).

How the configuration was reached (5 s error; R_01 / R_02 / R_03 / R_04 / R_05 / R_06, "-" = not run):

| step | | mean of those run |
|---|---|---|
| every observation linearized when its frame is 5 frames old (A1) | 2.63 / - / 1.16 / - / 3.35 / - | |
| per-point linearization, keyframes only, constant calibration (K2) | 0.89 / - / 0.87 / - / 1.61 / - | |
| + calibration walk, gating as `fast.cpp` (B1; R_01, R_03: W3) | 0.68 / 2.03 / 0.62 / 2.20 / 1.16 / 2.12 | 1.47 |
| + non-keyframe observations, inertial elimination (N1) | 0.64 / 1.50 / 0.55 / 1.59 / 0.86 / 1.38 | 1.09 |
| + points kept through gaps of 30 s (N5) | 0.57 / 1.50 / 0.55 / 1.59 / 0.86 / - | |
| + Jacobians at the current estimates (N8) | 0.50 / 1.34 / 0.60 / 1.12 / 0.69 / 0.79 | 0.84 |

The runs are reproducible: with the observations fixed, a perturbation of the last digit of the pixel noise changes
nothing to three digits (N8 repeated: 0.50 / 1.34 / 0.62 / 1.12 / 0.68 %). The spread quoted for `fast.cpp` comes
from its tracker, which the bracket estimator does not have; what is not known is how the result depends on the
observation set.

Elimination policy and latents, everything else as N8:

| | R_01 | R_02 | R_03 | R_04 | R_05 | R_06 | mean |
|---|---|---|---|---|---|---|---|
| `POL=2` known (N8) | 0.50 % (0.043 m) | 1.34 % (0.559 m) | 0.60 % (0.049 m) | 1.12 % (0.626 m) | 0.69 % (0.292 m) | 0.79 % (0.820 m) | 0.84 % (0.40 m) |
| `POL=0` conservative, uniform (N9) | 0.53 % (0.093 m) | 1.10 % (0.468 m) | 0.54 % (0.054 m) | 0.99 % (0.572 m) | 0.77 % (0.354 m) | 0.86 % (0.732 m) | 0.80 % (0.38 m) |
| `POL=3` conservative, by coupling | 0.55 % (0.085 m) | 1.20 % (0.524 m) | 0.53 % (0.055 m) | | | | |
| `POL=0`, 30 latents, `SEL=0` | 0.56 % (0.050 m) | 1.62 % (0.682 m) | 0.56 % (0.043 m) | | | | |
| `POL=0`, 30 latents, `SEL=2` | 0.56 % (0.049 m) | 1.58 % (0.660 m) | 0.56 % (0.044 m) | | | | |
| `POL=2`, 30 latents, `SEL=2` | | 1.34 % (0.558 m) | 0.58 % (0.047 m) | | | | |

- The conservative weights (copies whose weights sum to 1) cost nothing in accuracy here: 0.80 against 0.84 % on
  the mean, better on four recordings of six.
- Latents do not help, with either policy; the two selection metrics tried (sigmas, displacement in bearing and
  inverse distance) cannot be told apart. With conservative weights they make R_02 worse (1.10 to 1.6 %), not
  understood.
- 12 keyframes instead of 7: 1.37 % (R_02), 0.57 % (R_03): no gain.

Earlier variants, on N1: 30 latents 0.63 / 0.58 % (R_01 / R_03), calibration walk ten times faster 0.70 / 0.63 %.

How many observations are used (N8): 81 to 83 % of the logged observations of all frames end as rows of the block;
1.4 to 2.8 % are dropped because their point was not mature when a non-keyframe left; 4 to 7 % are gated; the rest
belong to tracks dropped after three gated observations.

Simulation (`tools/brksim.sh`, well excited, near scene; full bundle adjustment: 0.059 m, NEES 2.5):
keyframes only 0.070 m, NEES 2.5 to 3.0; non-keyframes through their inertial factors 0.103 m, NEES 15 (few of
their observations are used there, the points being immature, and the early linearization of the inertial factors
is over-confident; with 10 newest frames 0.095 m, NEES 6). So the configuration that is best on LaMAria is
over-confident in the simulation: its consistency on real data is not established.

## Every observation linearized early, once (added 2026-11-22, later the same day)

The aim of the design is that all observations, of keyframes and non-keyframes, are in the linear model. N8 already
linearizes the non-keyframes' observations early (when the frame leaves the newest 5) and the keyframes' late.
`EARLY=1` linearizes every observation as soon as its frame leaves the newest `NR` and its point is mature
(`MATSIG`; with a large value: at once), with first-estimate Jacobians for frames and points (`FEJ=1`: Jacobians at
the linearization points of the variables already in the block, at the current estimates for those not yet there).
A non-keyframe waits up to `NKHOLD` frames for its immature points, then goes.

**What was wrong with early linearization.** In the simulation, with a window longer than every track (so that no
approximate elimination is involved), linearizing late is consistent (NEES 2.0, 0.042 m) and linearizing early is
not (NEES 17 to 21, 0.058 to 0.061 m), whatever the Jacobians. The cause was the point parametrization: bearing and
inverse distance from a *frozen world anchor*. The term that a linearization made once drops is the product
(inverse-distance error) x (position error of the observing frame relative to the origin of the point); with a frozen
origin that position error is the absolute one and contains every later correction of the window, although such a
correction is common to the frame that first saw the point and to the one observing it.

**Host-relative points (`HOST=1`).** The origin of a point is the camera position of a host frame at that frame's
*current* estimate (the bearing stays in a frozen chart); the observation gets a Jacobian on the host's pose. When
the host is eliminated the point moves to the newest keyframe: exact for its value, its rows re-expressed with the
Jacobians of the change. Only the position of the observer relative to the host then enters the dropped product.
Simulation, six seeds (full bundle adjustment 0.035 m, NEES 1.9; keyframes only, late: 0.042 m, NEES 2.0, 5 % of the
observations linearized):

| everything linearized early, FEJ | world anchor | host-relative |
|---|---|---|
| all frames kept 40 frames (no approximate elimination) | 0.061 m, NEES 20.6 | 0.046 m, NEES 3.0 |
| keyframes + non-keyframes, non-keyframe eliminated from vision, IMU merged | 0.045 m, NEES 13.7 | 0.041 m, NEES 3.1 |
| keyframes + non-keyframes, non-keyframe eliminated with its inertial factors | 0.058 m, NEES 16.6 | 0.048 m, NEES 3.0 |

95 % of the observations are linearized in all of them.

LaMAria, 5 s error (ATE), everything else as N8 (`POL=2`, gating, calibration walk, `NKIMU=1`, `GAPMAX=300`):

| | R_01 | R_02 | R_03 | R_04 | R_05 | R_06 | mean |
|---|---|---|---|---|---|---|---|
| N8: keyframes late, Jacobians at current estimates, world anchor | 0.50 % (0.043 m) | 1.34 % (0.559 m) | 0.60 % (0.049 m) | 1.12 % (0.626 m) | 0.69 % (0.292 m) | 0.79 % (0.820 m) | 0.84 % |
| E1: all early, FEJ, world anchor | 0.61 % (0.047 m) | 1.97 % (0.685 m) | 0.59 % (0.056 m) | | | | |
| H1: all early, FEJ, host-relative | 0.55 % (0.046 m) | 1.26 % (0.505 m) | 0.54 % (0.051 m) | 1.37 % (0.753 m) | 0.65 % (0.276 m) | 1.03 % (0.831 m) | 0.90 % |
| H3: H1 without maturity test or track dropping | 0.66 % (0.051 m) | 1.24 % (0.497 m) | 0.53 % (0.041 m) | 1.38 % (0.756 m) | 0.67 % (0.296 m) | 1.03 % (0.892 m) | 0.92 % |
| H4: H1 with conservative weights (`POL=0`) | 0.49 % (0.048 m) | 1.37 % (0.568 m) | 0.52 % (0.045 m) | 1.36 % (0.716 m) | 0.69 % (0.297 m) | 1.09 % (0.854 m) | 0.92 % |
| H6: host-relative, keyframes late, FEJ | 0.53 % (0.044 m) | 1.23 % (0.489 m) | 0.55 % (0.051 m) | 1.38 % (0.765 m) | 0.67 % (0.277 m) | 1.05 % (0.843 m) | 0.90 % |
| X1: H1 with Jacobians at current estimates | 0.59 % (0.049 m) | 1.39 % (0.586 m) | 0.58 % (0.053 m) | 1.47 % (0.779 m) | 0.66 % (0.321 m) | 1.20 % (0.834 m) | 0.98 % |
| H5: H6 with Jacobians at current estimates | 0.57 % (0.048 m) | 1.41 % (0.601 m) | 0.55 % (0.050 m) | 1.42 % (0.775 m) | 0.66 % (0.310 m) | 1.07 % (0.784 m) | 0.95 % |
| H2: H1, non-keyframe eliminated from vision, IMU merged | 0.62 % (0.052 m) | 1.36 % (0.544 m) | 0.54 % (0.050 m) | | | | |
| `fast.cpp`, same observations | 0.57 % (0.074 m) | 1.52 % (0.653 m) | 0.50 % (0.073 m) | 1.35 % (0.739 m) | 0.77 % (0.335 m) | 1.18 % (0.779 m) | 0.98 % |

- With host-relative points, first-estimate Jacobians are better than current ones on LaMAria (0.90 against 0.95 to
  0.98 %); with the world anchor it was the other way round (R_02: 1.97 against 1.32 %). The simulation says the
  opposite for host-relative points (next section); an earlier version of this line claimed agreement, wrongly.
- Linearizing everything early costs nothing against linearizing the keyframes late once the points are
  host-relative (H1 0.90, H6 0.90 %).
- N8 stays the best mean (0.84 %) through R_04 and R_06 (1.12 and 0.79 % against about 1.4 and 1.05 % for every
  host-relative variant). Not understood; both are recordings where all the estimators over-estimate the scale.

Observations used on R_02: H1 78 % linearized, 5 % gated, 12 % of tracks dropped after three gates, 2.6 % lost with
a non-keyframe; H3 86 % linearized, 10.5 % gated, none lost (the remaining 3.5 % are still raw when the recording
ends or belong to points seen once).

Other points of the same request:
- the observation factor has no division by the inverse distance: it is the projection of
  `R'(Ra m + rho (c_host - p)) - rho t_c`, linear in `(u, v, rho)` before the projection;
- a non-keyframe is eliminated when its rows are made, so writing its pose relative to the previous keyframe is a
  linear change of the variables being eliminated and changes nothing; the relative form that matters is the
  point's origin, above.

## Fewer keyframes, latents, and what lifted points would need (2026-11-22, afternoon)

**A bug fixed.** At the first slide (the end of the initial bundle adjustment) many frames leave the newest `NR` at
once. With few keyframes kept, some were eliminated before the others had their dense columns, and the observations
of those were written at column -1. With `FEJ=1` they were dropped by accident (their linearization point was unset:
"behind the camera", about 4000 observations on R_01), with `FEJ=0` the block was corrupted (simulation: metres of
error from the first frame). Only configurations with `NKF` below about 3, or `KFGAP=1`, were affected; none of the
results above. Now every frame older than the newest `NR` gets its columns before anything is eliminated. LaMAria
results with one keyframe are unchanged by the fix (u25c against K1L30 below: equal to 0.01 %).

**Keyframes kept, elimination policy, latents.** LaMAria, 5 s error (ATE); everything linearized early, FEJ,
host-relative points (H1/H4 with `NKF` and `LAT=30 SEL=0`):

| | R_01 | R_02 | R_03 | R_04 | R_05 | R_06 | mean |
|---|---|---|---|---|---|---|---|
| weights (`POL=0`), 7 keyframes (H4) | 0.49 % (0.048 m) | 1.37 % (0.568 m) | 0.52 % (0.045 m) | 1.36 % (0.716 m) | 0.69 % (0.297 m) | 1.09 % (0.854 m) | 0.92 % (0.42 m) |
| weights, 3 keyframes | 0.47 % (0.063 m) | 1.43 % (0.599 m) | 0.53 % (0.051 m) | | | | |
| weights, 1 keyframe | 0.57 % (0.098 m) | 1.55 % (0.633 m) | 0.59 % (0.052 m) | 1.44 % (1.177 m) | 1.08 % (0.818 m) | 1.44 % (5.450 m) | 1.11 % (1.37 m) |
| weights, 7 keyframes, 30 latents | 0.53 % (0.044 m) | 1.28 % (0.518 m) | 0.51 % (0.043 m) | | | | |
| weights, 3 keyframes, 30 latents | 0.52 % (0.044 m) | 1.29 % (0.518 m) | 0.52 % (0.042 m) | | | | |
| weights, 1 keyframe, 30 latents | 0.52 % (0.044 m) | 1.30 % (0.519 m) | 0.53 % (0.038 m) | 1.36 % (0.737 m) | 0.69 % (0.272 m) | 1.09 % (0.702 m) | 0.92 % (0.39 m) |
| known (`POL=2`), 7 keyframes (H1) | 0.55 % (0.046 m) | 1.26 % (0.505 m) | 0.54 % (0.051 m) | 1.37 % (0.753 m) | 0.65 % (0.276 m) | 1.03 % (0.831 m) | 0.90 % (0.41 m) |
| known, 3 keyframes | 0.51 % (0.043 m) | 1.17 % (0.448 m) | 0.55 % (0.050 m) | | | | |
| known, 1 keyframe | 0.46 % (0.038 m) | 1.20 % (0.475 m) | 0.56 % (0.063 m) | 1.41 % (0.739 m) | 0.82 % (0.404 m) | 1.13 % (0.900 m) | 0.93 % (0.44 m) |
| known, 1 keyframe, 30 latents | 0.54 % (0.045 m) | 1.28 % (0.520 m) | 0.52 % (0.048 m) | 1.36 % (0.736 m) | 0.68 % (0.274 m) | 1.05 % (0.686 m) | 0.91 % (0.39 m) |

- With the conservative weights the filter gets worse as keyframes are removed (0.92 to 1.11 %, ATE 0.42 to 1.37 m),
  and 30 latents bring it back completely: one keyframe and 30 latents equal seven keyframes, at about half the time
  per frame (105 to 160 ms against 180 to 380 ms on two threads). With latents the number of keyframes and the policy
  no longer matter.
- With the scalar taken as known, the number of keyframes matters little (0.90 to 0.93 %) and latents change nothing.
- 60 latents equal 30. Selection metric with one keyframe (R_01..R_03): `SEL=0` 0.52 / 1.30 / 0.53, `SEL=1`
  0.53 / 1.28 / 0.53, `SEL=2` (displacement in bearing and inverse distance) 0.49 / 1.39 / 0.55.
- Weights in proportion to the squared coupling (`POL=4`, new): 0.54 / 1.41 / 0.51 against 0.49 / 1.37 / 0.52 for
  uniform weights. No gain.
- Jacobians at the current estimates (`FEJ=0 RELIN=2`) with weights: 7 keyframes 0.53 / 1.57 / 0.54 / 1.60 / 0.71 /
  1.47 % (mean 1.07 %, ATE 0.69 m); 1 keyframe and 30 latents 0.53 / 1.28 / 0.54 / 1.41 / 0.66 / 1.20 % (0.94 %,
  0.45 m). First-estimate Jacobians stay better on LaMAria.

**What a weighted elimination loses** (new figures in the log). When a scalar of a frame is eliminated, a copy of
its dense row, scaled by the square root of a weight, goes to each coupled point; the weights sum to one. Measured
on R_01 and R_02 for the scalars of keyframes:

| | points' share of the information on the scalar | coupling of the points kept (uniform weights) |
|---|---|---|
| 7 keyframes | 2.0 to 2.5 % | 73 to 76 % |
| 1 keyframe | 5.6 to 6.1 % | 54 to 59 % |

(the share is averaged over the 15 scalars of a frame, 9 of which no point depends on; for the pose it is about 2.5
times larger). Weights in proportion to the squared coupling keep 89 % at 7 keyframes. For a direction on which the
points hold the share mu of the information (points fixed), those weights keep the fraction 1 - mu of every point's
coupling, and uniform weights keep less. So under weights the directions worth keeping as latents are those with the
largest share, which is what `SEL=0` ranks (the eigenvalues of sum G'G in whitened coordinates are these shares);
with 30 latents the kept directions hold 98 to 99 % of the coupling. `SEL=2` of `docs/latent_selection_metric.md`
ranks by how much a wrong prediction of a dropped direction displaces the points, which is the question for the
"known" policy; it is not better there either (above, and simulation below).

**Simulation** (`tools/brksimseeds.sh`, six seeds; full bundle adjustment 0.035 m, NEES 1.8; all early,
host-relative, non-keyframes eliminated with their inertial factors; position error, NEES position / attitude):

| keyframes | FEJ, known | FEJ, weights | current Jacobians, known | current Jacobians, weights | current, 30 latents |
|---|---|---|---|---|---|
| 7 | 0.048 m, 3.0 / 2.8 | 0.045 m, 2.7 / 2.5 | 0.036 m, 1.9 / 2.1 | 0.035 m, 1.8 / 1.9 | 0.037 m, 1.9 / 2.1 |
| 3 | 0.051 m, 3.2 / 3.6 | 0.048 m, 2.8 / 3.1 | 0.044 m, 3.0 / 3.9 | 0.040 m, 2.4 / 3.2 | 0.044 m, 3.0 / 3.9 |
| 1 | 0.054 m, 3.8 / 4.6 | 0.051 m, 2.8 / 3.8 | 0.043 m, 3.3 / 4.2 | 0.040 m, 2.1 / 2.6 | 0.044 m, 3.1 / 4.1 |

- Jacobians at the current estimates, with the linearization points re-centred, reach the full bundle adjustment
  with 7 keyframes; first-estimate Jacobians are 30 % worse. LaMAria says the opposite (above). Not understood.
- The maturity threshold has no effect: with all frames kept 40 frames (no approximate elimination), FEJ gives
  0.046 m for `MATSIG` = 0.2, 0.05, 0.02 and without the test; current Jacobians give 0.0345 m, linearized early or
  late. In the simulation the linearization of the inverse distance when an observation is ingested costs nothing.
- Fewer keyframes cost 10 to 20 %, and latents do not bring it back (they give the figures of the "known" policy);
  weights are the best policy here. The loss is the change of host: with 7 keyframes, moving every point to the new
  keyframe as soon as there is one (`REHOST=1`, diagnostic) gives 0.039 m (weights) and 0.044 m (known), the figures
  of one keyframe. The change of host is the one step where a product (inverse distance) x (displacement between
  two hosts) is linearized and then frozen; with one keyframe it happens at every keyframe, with seven once in seven.
  On LaMAria the same comparison shows no loss (one keyframe with latents equals seven keyframes).

**Lifted points: what was missing** (written before the port; the port is the next section). In `fast.cpp` an observation is linear in the lifted vector
`l = [x_b, rho, rho v_b, rho g_b, rho b_a]` only in the frame that hosts the point, and the change of host along one
inertial link is linear in `l` (exact in rho, velocity, gravity direction and accelerometer bias; first order in
rotation, gyro bias and the deviation from the inertial prediction). With every observation linearized when its
frame leaves the newest `NR`, the host therefore has to be the newest linearized frame, and every point changes
host at every frame. Against the present code:

1. Point origin and chart in the host's camera frame (now: host position only, chart frozen in the world); the raw
   observation factor gets the Jacobian on the host's rotation (`obsRes`).
2. Host = the newest frame older than the newest `NR` (now: the newest keyframe, changed when it is eliminated).
3. Point blocks with 13 columns, rows `[R (13) | C (dense) | c]`, used in the solve as `R l(host, point) + C dx - c`
   with `l` at the current estimates (`ell`, `ellS`, `ellE` of `fast.cpp`); now `A (f - lin) + C dx - d` with 3
   columns. The 3 is written into `ingestOb`, `processPoints`, `elimScalar`, `elimBlockKnown`, `compressLatents`,
   `linearize`, `cost` and the covariance.
4. The transport at every frame (`fast.cpp`, `marginalizeOldestSq`, step 3): `l_old = T l_new + K [d_old; d_new] + c`,
   `T` from the preintegration of one frame interval (`makeLink`, already included from `farlift.cpp`), `K` on the
   30 scalars of the two frames, then one QR per point. It replaces `rehost`.
5. Rows of the host's own observations: two rows on the first four components, no pose columns, a column for the
   rotation of the observing camera (`fast.cpp`, step 1). It replaces `ingestOb`.
6. No linearization point for the point any more (nothing is linearized in it); `FEJ` then only concerns `K` and
   the inertial rows. Consistency to be checked in the simulation; the maturity test should become unnecessary.
7. Unchanged: dense block, elimination policies, latents (`SEL=1` and `SEL=2` need the 13-column form), calibration
   walk, elimination of non-keyframes with their inertial factors, gating, accounting.

Cost: a point block has up to 13 rows instead of 3, and the solve adds (rows) x (dense columns)^2 per point and
iteration, so the dense block must be small. One keyframe and 30 latents (above) is that configuration.

What the measurements say about the gain: in the simulation the present filter loses nothing at ingestion and
10 to 20 % at the changes of host when few keyframes are kept, which is the step the transport makes exact in rho;
on LaMAria neither loss is visible. The lifted prior is evaluated at current estimates, the regime that is better
in the simulation and worse on LaMAria.

## Lifted points (2026-11-22, evening)

Request: port the lifted points, a point changing host only when its host is marginalized.

**What was built** (`LIFT`, in `brk.cpp`; the description is at the member `lift`).

- A lifted point has a 13-column block on `l = [x_b, rho, rho v_b, rho g_b, rho b_a]`, its chart fixed in the body
  frame of its host keyframe; the solve evaluates `l` at the current estimates (Jacobians `ellS`, `ellE`).
- It stays in its host until the host is eliminated, then its rows are transported to the newest keyframe with the
  map of `fast.cpp` (`rehostLift`: `l_old = T l_new + K [d_old; d_new] + c`, `T` from the preintegration between the
  two hosts). A frame classified as a non-keyframe hosts nothing (its new points, which have no rows yet, move to the
  newest keyframe at once), so a transport always goes from a keyframe that leaves to the newest one.
- `LROW=1` (default): the row of an observation made in another frame is written through the inertial link between
  host and observer, `l_observer ~ M l_host`, so it is linear in the lifted vector of the host; the poses of the two
  frames enter to first order only for what the link does not explain. `LROW=0`: the row is on `(x_b, rho)` with the
  two poses, as for a non-lifted host-relative point.
- `LIFT=2`: a point is lifted from its first row. `LIFT=1`: it has the non-lifted form (frozen chart, three
  parameters) until its host leaves for the first time, and is converted then (`toLifted`).
- `LBACK=1` (default): a lifted point that is no longer observed goes back to three rows (`unlift`) and waits at no
  cost; it is lifted again when it is seen again. A point that is dropped is linearized in its three parameters and
  what its rows say of the dense variables is kept (`finishRows`).
- Other switches: `LHOST=1` transports to the oldest keyframe left; `LFEJ` where the transport is linearized.

Checks (`CHK=1`, printed at the end of a run), on simulated and real data: the transport map against the geometry
1e-12, its derivative on the point against finite differences 4e-10, a row through the inertial link against the
geometric residual 1e-10, rows against the observation model under small changes of point, observer and host to
second order, the inertial samples kept between two hosts spanning the time between them to 1e-11 s, the residual
kept by the way back to three rows 5e-8. The non-lifted results are unchanged by the port.

**What it does in the simulation.** The simulation used so far is strongly excited (`EXCITE=15`), and there every
filter was already at the full bundle adjustment. With weak excitation (`EXCITE=3`) the picture is another one
(`tools/brksimseeds.sh`, 12 seeds; position error, NEES position / attitude):

| `EXCITE=3`, three cameras that share no point | |
|---|---|
| full bundle adjustment | 0.098 m, 7.4 / 4.4 |
| all frames kept 40 frames, linearized when they leave (late), current Jacobians | 0.081 m, 5.1 / 3.7 |
| all frames kept 40 frames, linearized at 0.5 s (early), current Jacobians | 0.291 m, 236 / 8 |
| the same, FEJ | 0.238 m, 316 / 11 |
| 7 keyframes, early, not lifted, current Jacobians | 0.263 m, 169 / 7 |
| 7 keyframes, early, not lifted, FEJ | 0.244 m, 284 / 10 |
| 7 keyframes, early, not lifted, 20 newest frames raw | 0.122 m, 18 / 7 |
| 1 keyframe, early, not lifted, current Jacobians | 0.273 m, 197 / 11 |
| 3 keyframes, lifted at the first host change (`LIFT=1`) | 0.316 m, 281 / 28 |
| 7 keyframes, lifted from the first row, rows with the two poses (`LROW=0`) | 0.278 m, 198 / 8 |
| 7 keyframes, lifted from the first row, inertial-link rows | 0.088 m, 9.2 / 15.7 |
| 1 keyframe, lifted from the first row, inertial-link rows, weights | **0.073 m, 3.1 / 2.5** |
| the same, 3 newest frames raw | 0.062 m, 2.2 / 2.0 |
| the same, known | 0.091 m, 16.6 / 16.0 |
| the same, 30 latents | 0.089 m, 10.9 / 11.2 |
| the same, FEJ | 0.220 m, 134 / 4 |

- With weak excitation, linearizing an observation at 0.5 s costs a factor of three and the filter is grossly
  over-confident, even with no approximate elimination at all; the number of keyframes, the policy and the latents do
  not matter. What is frozen too early is the product (inverse distance) x (displacement between host and
  observer): the scale.
- The lifted row through the inertial link removes it: the displacement enters as `rho x` (velocity, gravity, bias
  of the host), exact in `rho`. The filter is then at the level of the full bundle adjustment and consistent with one
  keyframe, weights and current Jacobians. The maturity test and the re-centring no longer change anything.
- Lifting only at the host change, or lifted rows written with the two poses, gain nothing: the gain is in how the
  early rows are written.
- First-estimate Jacobians do not go with the lifted rows (0.22 m).
- With strong excitation (`EXCITE=15`, full bundle adjustment 0.039 m) the same configuration gives 0.044 m (NEES
  2.2 / 2.2), 0.037 m with 30 latents; with 7 keyframes it is worse (0.068 m; the links host-observer are long).
  Not lifted, 7 keyframes, current Jacobians: 0.039 m.
- With 600 points instead of 120 (`NPTS`, 6 seeds): full bundle adjustment 0.041 m, not lifted 0.075 m (NEES 10),
  lifted 0.039 m (NEES 1.5 / 1.9).

**LaMAria** (5 s error and ATE; everything linearized early, host-relative, one keyframe and current Jacobians for
the lifted rows unless said):

| | R_01 | R_02 | R_03 | R_04 | R_05 | R_06 | mean |
|---|---|---|---|---|---|---|---|
| not lifted, FEJ, weights, 1 keyframe, 30 latents (K1L30) | 0.52 % (0.044 m) | 1.30 % (0.519 m) | 0.53 % (0.038 m) | 1.36 % (0.737 m) | 0.69 % (0.272 m) | 1.09 % (0.702 m) | 0.92 % (0.39 m) |
| not lifted, FEJ, known, 7 keyframes (H1) | 0.55 % (0.046 m) | 1.26 % (0.505 m) | 0.54 % (0.051 m) | 1.37 % (0.753 m) | 0.65 % (0.276 m) | 1.03 % (0.831 m) | 0.90 % (0.41 m) |
| not lifted, current Jacobians, weights, 1 keyframe, 30 latents | 0.53 % (0.046 m) | 1.28 % (0.526 m) | 0.54 % (0.040 m) | 1.41 % (0.739 m) | 0.66 % (0.355 m) | 1.20 % (0.974 m) | 0.94 % (0.45 m) |
| lifted from the first row, inertial-link rows: weights | 0.61 % (0.101 m) | 1.62 % (0.672 m) | 0.66 % (0.050 m) | 1.59 % (1.147 m) | 1.05 % (0.977 m) | 1.71 % (6.202 m) | 1.21 % (1.52 m) |
| the same, 30 latents | 0.55 % (0.047 m) | 1.50 % (0.620 m) | 0.53 % (0.035 m) | 1.42 % (0.769 m) | 0.67 % (0.353 m) | 1.07 % (0.980 m) | 0.96 % (0.47 m) |
| the same, 60 latents | 0.58 % (0.048 m) | 1.41 % (0.578 m) | 0.51 % (0.036 m) | 1.42 % (0.769 m) | 0.65 % (0.305 m) | 1.02 % (0.676 m) | 0.93 % (0.40 m) |
| the same, 30 latents, 3 newest frames raw | 0.55 % (0.046 m) | 1.51 % (0.625 m) | 0.53 % (0.035 m) | 1.43 % (0.770 m) | 0.67 % (0.361 m) | 1.07 % (1.046 m) | 0.96 % (0.48 m) |
| the same, known | 0.68 % (0.095 m) | 1.31 % (0.434 m) | 0.53 % (0.064 m) | 1.77 % (0.951 m) | 0.78 % (0.440 m) | 1.33 % (1.749 m) | 1.07 % (0.62 m) |
| the same, known, 30 latents | 0.56 % (0.047 m) | 1.37 % (0.549 m) | 0.50 % (0.043 m) | 1.40 % (0.756 m) | 0.63 % (0.293 m) | 1.01 % (0.658 m) | 0.91 % (0.39 m) |
| the same, weights, FEJ | 0.62 % (0.102 m) | 1.63 % (0.673 m) | 0.63 % (0.051 m) |  |  |  |  |
| the same, weights, 3 keyframes | 0.51 % (0.072 m) | 1.57 % (0.667 m) | 0.55 % (0.049 m) |  |  |  |  |
| lifted at the first host change, rows with the two poses, FEJ, 30 latents | 0.54 % (0.045 m) | 1.47 % (0.613 m) | 0.52 % (0.034 m) |  |  |  |  |
| the same, known, 7 keyframes | 0.57 % (0.047 m) | 1.40 % (0.580 m) | 0.51 % (0.048 m) |  |  |  |  |

- No gain on these recordings: the best lifted variants are at the level of the non-lifted filter (0.92 %), the
  variant that is best in the simulation (weights, no latents) is clearly worse (R_06: 6 m).
- The reason is stereo. In these logs 36 to 45 % of the observations are in a stereo pair, and the points seen in
  stereo at least once carry 57 to 70 % of the observations (`tools/stereoshare.py`): the inverse distance is known
  from the first frame, so the product that the lifted row keeps exact was not being frozen at a wrong value.
  The simulation says the same once it is given a stereo pair (`SIMSTEREO=0.1`: the points of one camera, seen also
  by a second one 0.1 m aside; `EXCITE=3`, 360 points, 12 seeds):

| | one camera per point | stereo, 0.1 m |
|---|---|---|
| full bundle adjustment | 0.100 m, 10.4 / 4.2 | 0.027 m, 2.5 / 2.9 |
| not lifted, 1 keyframe, current Jacobians | 0.177 m, 77 / 14 | 0.030 m, 2.6 / 2.6 |
| not lifted, 1 keyframe, FEJ | 0.223 m, 134 / 28 | 0.028 m, 2.6 / 3.4 |
| not lifted, 7 keyframes, FEJ | | 0.026 m, 2.5 / 3.5 |
| lifted, inertial-link rows, 1 keyframe, weights | 0.064 m, 2.6 / 2.3 | 0.034 m, 2.3 / 2.3 |
| the same, 30 latents | | 0.026 m, 2.6 / 3.2 |

  With stereo every variant is at the full bundle adjustment, first-estimate Jacobians are no worse than current
  ones, and the lifted filter with weights alone is the worst of them: the pattern of the LaMAria table.
- Time: 0.15 to 0.35 s per frame on two threads on a loaded machine (65 ms on four threads alone, one keyframe).

My reading of what follows for LaMAria (not measured): the remaining error (scale, 1 to 1.7 % on R_02, R_04,
R_06) is not a linearization of the points. With stereo fixing the depths, the scale of the filter is the scale of
the stereo calibration, which the filter estimates causally (camera rotations with a random walk) and the batch from
the whole recording.

## How to run

    ./build_brk.sh [name]                      # build/<name>, through tools/memguard.sh
    ./build/brk selftest
    tools/brksim.sh 100 1 [base|lat|nk]        # simulation variants
    ./run_brk.sh <tag> <seq> XGA1 [ENV=...]    # one recording; out/lamaria/<seq>_brk_<tag>.{txt,log,sum,rpe}
    tools/brkq.sh <jobs file> [parallel] [threads]
    ./run_fix.sh <tag> <seq> XGA1 [ENV=...]    # fast.cpp on the same observations

The observation logs `out/lamaria/<seq>_XGA1.obs` come from `fast.cpp` run with `OBSLOG=<file> OBSLOGALL=1`
(`out/jobs/run_xga.sh`).

Working configuration:
`CAL=r0r1 CALROT1=.3 POL=2 GATEMODE=1 GATE=3.5 NKIMU=1 GAPMAX=300`.

## Not done

- No tracker of its own: observations and their gating come from a `fast.cpp` run; the photometric weights of
  `fast.cpp` are not in the logs (unit weights here).
- Lifted points on stereo data bring nothing (section "Lifted points"); a recording with one camera, or cameras
  that share no point, has not been run.
- Calibration beyond the camera rotations (IMU scale and axes, time offsets, intrinsics).
- Speed: about 0.3 to 0.5 s per frame on two threads.
