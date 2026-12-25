# The srif estimator: design overview

`srif` is a visual-inertial estimator for a stereo (or N-camera) rig with one IMU. It is a fixed-lag smoother: the
newest frames are solved as a small bundle adjustment at every frame, and everything older is kept as a linear
square-root information factor in which points are never coupled to each other. It reads a tracks file (inertial
samples and corner tracks) and the images, and writes one pose per frame.

This page says how it works and where each part is. It does not repeat measurements or history:

- what was tried, with the numbers: [tried.md](tried.md);
- ideas parked for later: [parked.md](parked.md);
- the full switch table and the build commands: [srif/core/README.md](../core/README.md); running it: [srif/README.md](../README.md).

**Conventions.** Paths `srif/...` are from the folder that holds `srif/`. A linked report (`startup.md`, ...) is a
dated copy in [reports/](reports/README.md). `R` is `experiments/msckf_curvature_cpp/causal/sliding_marg/real` of the
repository this folder comes from (the experiment directory: study scripts, outputs, frozen binaries; not part of
`srif/`). Every switch is an environment variable read once at the start (`srif/core/src/config.rs`
and the setup function of each module). A default comes from one of three places, and they differ:

- **C**: the code's value when the variable is not set;
- **S**: what `srif/run.sh` sets (every run goes through it);
- **P**: what the Aria profile `srif/profiles/aria.env` adds on a LaMAria recording (TUM-VI gets no profile).

"The default" is S + P: plain `srif/run.sh <tag> <seq>` on a LaMAria recording.

---

## 1. The pipeline in one picture

```
 recording (.vrs or PNG folders, imu0/data.csv)            TUM-VI: mav0 folders
        |
        |  srif-track (corner tracker, offline) -> tracks file: per frame "F t ni no",
        |                                          inertial segments "dt w a", corners "id cam x y"
        v
 +--------------------------- srif real <tracks> - <out.txt> ------------------------------+
 | main.rs, for every frame:                                                               |
 |   add_frame (optimize.rs)                                                               |
 |     predict the new frame from the last one with its inertial samples                  |
 |     photometric front end (photo/): align live templates, make new points   <- images  |
 |     observations = corner tracks + front-end observations; new points get a depth      |
 |     solve: Gauss-Newton on [linear block + raw factors of the newest frames]           |
 |     gate the newest frame's observations; solve again if any was removed               |
 |   photo_after: sky filter, observation log                                              |
 |   slide (slide.rs): frames leaving the raw window get dense columns, observations      |
 |     become rows, old frames are eliminated (elim.rs, latents.rs), keyrigs managed       |
 |   trajectory line: the newest frame as solved (before the slide)       -> out.txt       |
 +-----------------------------------------------------------------------------------------+
        |
        v
 srif-eval ate / rpe (srif/eval); score.sh (LaMAria's official scorer)
```

Terms used throughout:

- **Frame**: one image time of the tracks file, with a navigation state of 15 scalars: position, attitude,
  velocity, accelerometer bias, gyroscope bias (`nav.rs` `Nav`).
- **Raw window**: the newest `NR` frames (C 5; "the newest NR" in the code, `Brk::nr`). Their observations and
  inertial factors are **raw factors**, re-linearized at every iteration.
- **Block frame**: a frame that has left the raw window and is not yet eliminated. It has 15 columns in the dense
  block and a fixed **linearization point** (its estimate when it left the raw window).
- **Keyframe**: a block frame classified as key when it left the raw window: it shares less than `KFTHR` (0.7) of
  the last keyframe's points, or `KFGAP` (10) frames have passed. At most `NKF` stay (C 7, S 1).
- **Keyrig**: in the code always a **historical keyrig**, a keyframe whose 6 pose scalars stay in the dense block
  after the frame is eliminated, with the points it hosted (section 9). Keyframe and keyrig are different things.
- **Dense block**: the square-root information factor `Rx d = dx` (K x K, upper triangular) on the dense variables
  `[calibration | historical keyrigs (6 each) | latents | block frames (15 each)]`, with `d` = current value minus
  linearization point (`Brk::rx`, `Brk::dx`; sizes `Win::k`, `n_cal`, `n_hc`, `n_lat`).
- **Point rows**: per point at most 3 rows `[R_kk | C_k | d_k]` on its 3 parameters and the dense columns
  (`Pt::a`, `Pt::d`). A point is coupled to the dense variables, never to another point.
- **Latent**: a linear dense variable with a value and no state behind it. An eliminated frame's 15 scalars become
  latents; the `LAT` directions (C 0, S 30) that couple most to the points are kept (section 3).

The loop over the frames is `run_from` in `main.rs`; `run` around it restarts from a later first frame when the
start alignment asks for it, when the start runs away (`VIASN`), after a divergence (`DIVV`) or when tracking is
lost (`TRKLOST`, `TRKPTS`) (section 7); what crosses a restart is in `restart.rs`.

Where: `srif/core/src/main.rs`: `run`, `run_from`; `srif/core/src/brk.rs`: `Brk` (split into `w: Win`, read-only in
the parallel loops, and `pt`, the points); `srif/core/src/points.rs`: `Ob`, `Fr`, `Pt`, `Win`; `srif/core/src/io.rs`:
`load_rig`, `traj_line` (`t p(3) q(wxyz) v(3) ba(3) bg(3) observations points gated cumulative-ms`).
More: [BRACKET.md](reports/BRACKET.md) (the original description of the model).

## 2. The newest frames: raw window and the per-frame solve

**What it does.** At every frame the estimator minimizes one cost: the dense block and the point rows (quadratic in
the deviations from their linearization points) plus the raw factors of the raw window (Jacobians at the current
estimates). Gauss-Newton forms the normal equations on `N = K + 15 x (raw frames)` columns with every active point
eliminated (the square-root form is what is stored, the solve works on normal equations), solves them with a
pivoted LDL', and gives each point its step by back-substitution `dp = -Minv (bp + U' dq)`. A step is kept only if
the cost decreases. Damping only after a refused step and only on the raw frames (a stiffness-scaled damping stalls
the weak collective directions such as scale).

- **Iterations**: `ITERS` (C 8, S 1). With S: one iteration per solve, and a second solve when the gate removed an
  observation. `INITIT`, `INITITS`: more iterations in the first seconds (off).
- **Robust loss**: Huber on the norm of each whitened 2-vector residual, `HUBER` (C 1.5, S 1.5), applied as the
  weight `sqrt(h/|r|)` on residual and Jacobian.
- **Gate**: `GATEMODE=1 GATE=3.5` (S; C off). After the solve the newest frame's observations with a whitened
  residual above `GATE` are removed and the solve is repeated (`GATEMIN`: only if more than n). A track gated
  `STRIKES` (3) times is dropped for good (`Brk::dead`). The same threshold refuses an observation that would
  become rows (`ingest_ob`). `GATE2`, `PHW2GATE` (off) change the threshold for old points and the residual judged
  (section 4); `STRIKEYOUNG`, `STRIKEHEAL`, `SIGSTRIKE` (off) change what a strike does (section 4); `GATELOG` logs
  every judgment of the newest-frame gate.
- **Probation**: `PROB=3` (S; C 0). A point with no rows takes part in the solve only once its raw observations span
  3 frames, or two cameras saw it in one frame (`PROBST`, C 1). Until then its observations stay on their frames and
  leave with them, and its depth is triangulated every frame for the front end's prediction.
- **Depth initialization**: a new point starts at inverse distance `RHO0` (0.1) on its first ray. With two
  observations, `init_depth` searches the inverse distance on a grid (0.003 to 8, factor 1.25) and refines it by a
  few Gauss-Newton steps, the frames fixed. A point seen again after a gap takes its value from its rows. A track
  seen again after more than `GAPMAX` frames (C 30, S 300) is a new point (`io.rs`).
- **Which points outlive a gap** (`hold.rs`). By default the reader gives every track the last frame it is observed
  in the whole file (`Brk::last_fr`), and a point with rows and no raw observations is removed only once that frame
  is past: a point survives a gap because the file says it returns (an oracle. The corner tracks of `srif-track`
  have no gaps: there it only keeps a point whose observations were gated while its track goes on, which the newest
  frame also tells. On merged tracks with gaps, such as the `O` rows, it holds a point for as long as the file
  says). `HOLD=1` (off) makes this
  causal: `last_fr` is the newest frame seen so far, a track seen in the newest frame is taken to go on (so a
  point whose raw observations were all gated stays while its track is reported, and goes one frame after the
  track's end instead of at it), and the points of `O` rows are held across a gap by a rule
  of the past only (age, quality, per-cell and total budget, least recently observed first); a held point
  observed again is an ordinary point with rows, as with the oracle.
- **Ties across a revisit** (`place.rs`). Holding points does not reach minutes: every point that might return
  would have to stay. `PLACE` (C off, P `PLACE=2`) keeps the old rig instead of the old points. The tracker of the `O` rows, which
  looks backwards only, names place frames along the way (a `K` line per feature of the frame) and retires them
  (`D` lines), and it searches for revisits only among the place frames that stand. In the filter a place frame is a
  keyframe that becomes a historical keyrig (section 13) holding its pixels: 6 pose scalars in the dense block and a
  list outside the estimator. When an `O` row of the newest frame carries the identifier of a pixel of a standing
  place rig that is old enough, a point is made at that moment from the rig's pixel, hosted in the rig (bearing in
  the rig's body chart; inverse distance from the rig's two cameras, or a wide prior around the two-view value), and
  the row is a raw factor on (newest frame, rig pose, point). The point goes when its observations end. Nothing is
  carried between the two visits but the rig's pose in the prior, with its covariance. What this leaves out: the
  rig-side pixel has no intrinsics columns and no row-time shift, and the points of a rig are independent given its
  pose. A known cost, with or without a tie: a place frame is a keyframe whatever the ordinary rule says, and its
  rig is made instead of an ordinary keyrig, so the frame's own kept points are not taken along. Where every
  frame is a new place and nothing is seen again (riding a vehicle) this shortens the estimated path a little, so
  the tracks should name no place frame there; a place rig that also keeps the frame's points is the open
  alternative. Also: with `PLACE` (as with `HOLD`) a track of the file ends one frame later than its last row,
  for the filter's own corner tracks too, so a run with the switch and no tie is not bit-identical to one
  without it.
- **Where the `O`, `K`, `D` rows come from** (`livesift.rs`, crate `srif/sift`). `LIVESIFT=1` (C off, P on): a SIFT
  tracker on its own threads beside the filter takes every second pair of grey images and the filter's predicted
  poses, and hands its rows over at a fixed frame, so the result does not depend on the timing or the number of
  threads. With `LIVESIFT=0` the rows are read from the tracks file (`TRACKS=<file>`), if it has any.

Observations are in **whitened ideal image coordinates**: the pixel is unprojected with the real camera model and
re-projected with an ideal camera (pinhole, or with `KB=1` (S) an equidistant-like fisheye), scaled so the noise is
one unit (`SIGPX`, S 0.3 px). Each observation has a scalar weight `Ob::w` (1 for corners and photometric points).

Where: `srif/core/src/optimize.rs`: `Brk::add_frame`, `Brk::solve`, `Brk::init_depth`; `srif/core/src/linearize.rs`:
`Brk::layout`, `Win::reduce`, `Brk::linearize`, `Brk::cost`; `srif/core/src/slide.rs`: `Brk::build_refs_f`;
`srif/core/src/cam.rs`: `Camera`, `Kb`.
Switches: `NR`, `ITERS`, `HUBER`, `GATE`, `GATEMODE`, `STRIKES`, `PROB`, `PROBST`, `RHO0`, `LAM0`, `TOLABS`.
More: [BRACKET.md](reports/BRACKET.md) "What was learned on the way".

## 3. The linear model: dense block, elimination, latents, first estimates, gauge

**A frame that leaves the raw window** gets its 15 dense columns and its linearization point (`ensure_blk`) and is
classified. When it is eliminated (`Brk::elim_frame`): its observations become rows (section 4); its inertial factors
become rows of the dense block, residual at the current estimates and Jacobians at the two frames' linearization
points (`ingest_imu`); its 15 scalars leave the dense block, velocity and biases first (no point depends on them, so
that part is exact), then the pose (`elim_states`); with `LAT > 0` they become latents instead.

With the default (`NKF=1 EARLY=1 NKIMU=1 NKHOLD=1 ELIMMAX=2 INITSTEP=1`, all S) one keyframe is kept. A non-keyframe
stays in the block until nothing raw is left on it or `NKHOLD` frames after it left the raw window, then goes like a
keyframe with both inertial factors linearized (`NKIMU`). At most `ELIMMAX` frames are eliminated per slide, and the
start-up window (`NINIT`, 20 frames) shrinks by `INITSTEP` per slide. Other modes: `DROPNK`, `EAGER` (`config.rs`).

**Eliminating a dense scalar that points depend on** (`elim.rs`). Exact marginalization of a scalar coupled to n
points would couple those points to each other (fill-in). To keep them decoupled, the dense block's row on the
scalar is split: each coupled point receives a copy scaled by `sqrt(w_k)` and rotates it into its own rows (one
Householder reflection per point), and the dense block drops the row. `POL` (C 0, S 0) sets the weights:
0, `w_k = 1/n` (conservative: nothing counted twice); 3, 4, proportional to the coupling or its square; 1, full
copies (over-confident); 2, the scalar taken as known given the rest of the block. `elim_scalars` does all the
scalars of a frame in one pass with the arithmetic of the scalar-by-scalar `elim_scalar_seq`.

**Latents** (`latents.rs`). The scalars of a leaving frame become latent columns (`to_latents`, a permutation in
place). When there are more than `LAT`, `compress_latents` whitens them (unit information from all rows that hold
them), rotates them to the principal directions of their coupling to the points (`SEL`, C 0: in sigmas of each
point) and eliminates the weakest with `POL`, keeping `LAT` (S 30). So the block keeps most of the coupling of
eliminated frames to the points without fill-in.

**First-estimate Jacobians** (`FEJ`, C 1, S 1). Every row is linearized at the linearization points of its frame
(set once, when it leaves the raw window) and of its point (set at its first rows), with the residual at the
current estimates, so rows do not claim information along directions the measurements cannot see. `FEJ=0`: current
estimates; `RELIN`: move linearization points to the current estimates (off).

**Gauge.** Nothing fixes the global position and the rotation about gravity except the prior of the first frame,
written into the dense block at the first frame (`io.rs`: position `POS0` 1 mm, yaw `YAW0` 1e-4 rad, tilt `TILT0`
(C 0.02, S 0.03 rad), velocity `VEL0` (C 0.02, S 0.1 m/s), `BA0` 0.1, `BG0` (C 0.003, S 0.01)). `GAUGE=1` measures how
much information the stored block holds along the four gauge directions (`gauge.rs`; diagnostic only).

Where: `srif/core/src/slide.rs`: `Brk::slide`, `elim_frame`, `ensure_blk`, `ingest_imu`, `elim_states`,
`erase_frame`; `srif/core/src/elim.rs`: `add_cols`, `ingest_rows`, `elim_free`, `elim_scalars`, `elim_scalar_seq`,
`elim_block_known`; `srif/core/src/latents.rs`: `to_latents`, `compress_latents`; `srif/core/src/gauge.rs`.
Switches: `NKF`, `KFTHR`, `KFGAP`, `NINIT`, `EARLY`, `NKIMU`, `NKHOLD`, `ELIMMAX`, `INITSTEP`, `POL`, `LAT`, `SEL`,
`FEJ`, `RELIN`, `GAUGE`.
More: [BRACKET.md](reports/BRACKET.md); [latent_selection_metric.md](reports/latent_selection_metric.md) (`SEL=2`).

## 4. The points

**Parametrization.** Three parameters `(u, v, rho)`: a bearing in a chart `Ra` and an inverse distance. With
`HOST=1` (S; C 0) the origin is the camera of the point's **host frame** at that frame's current estimate, so a
correction common to host and observer leaves the point alone; the chart is fixed in the world when the point is
made. Without `HOST` the origin is a frozen world anchor. `LOGRHO` writes rows on log(rho) (off).

**Raw, then rows.** A point's observations are raw while their frames are in the raw window. When a frame that holds
them leaves (with `EARLY=1`: as soon as the point is mature), all its observations in frames older than the raw
window are linearized together at one estimate of the point (`process_points`, `ingest_ob`: two rows each,
`INGALL=1`). One QR on the point's own 3 columns then keeps at most 3 rows with the point and sends the rest, which
no longer involve it, to the dense block (`reduce_blocks_pm`). The point stays a variable, re-solved every frame and
eliminated per point inside the solve: the code calls these "SCHUR points".

**Mature.** A point is mature when it has rows, or when the sd of its inverse distance with the frames fixed is below
`MATSIG` (C 0.2, S 0.2) times itself (`Win::mature`; `MATMARG=1`: frames free). Observations of an immature point on
a leaving non-keyframe are dropped (the final log counts them as "lost with a non-keyframe").

**Re-hosting.** When a host frame is eliminated its points move to the newest keyframe (`rehost_all_h`, `rehost`):
exact for the value; the rows are re-expressed in the new parameters with the Jacobians of the change at the
linearization points, and a new chart is taken if the point is far off the old chart's axis.

**What down-weights a point's rows or observations** (the code's names):

| mechanism | what it does | where |
|---|---|---|
| Huber loss (`HUBER`) | weight `sqrt(h/|r|)` on raw observations; frozen into the rows when they are made | `linearize.rs`, `slide.rs` `ingest_ob` |
| gate (`GATE`, `STRIKES`) | removes an observation (not a weight); a track dies after 3 strikes | `optimize.rs` `add_frame`, `ingest_ob` |
| probation (`PROB`) | a new point's observations are ignored until it is admitted | `slide.rs` `build_refs_f` |
| maturity (`MATSIG`) | decides when observations become rows; immature ones on a leaving non-keyframe are dropped | `points.rs` `mature`, `slide.rs` `elim_frame` |
| elimination weights (`POL`) | each coupled point gets the share `w_k` of an eliminated dense scalar's information | `elim.rs` |
| observation weight `Ob::w` | `WCORN WPH WMAP` (replayed log), `PHW` (front end), `REW` (found again), `CAM<k>_W` (auxiliary camera), `MRSIG` (matcher), `PLSW` (off) | `io.rs`, `photo/`, `mr.rs`, `pls.rs` |
| direction weight `Ob::wm` (`PHW2`, off) | a photometric observation from a patch alignment is weighted by w M instead of w: M = A F A^-1 from the patch's Gauss-Newton Hessian (F relative to the floor `PHW2MIN`, eigenvalues in [0, 1]), so an edge is down-weighted along itself only; gate and Huber see the weighted residual | `photo/align.rs` `w2_rel`, `photo/track.rs` `View::w2`, `points.rs` `Ob::wres` |
| gate without the direction weight (`PHW2GATE`, off) | with `PHW2=1`, the gates judge an observation that carries a matrix by w (project - z), the residual it would have without `PHW2`; the rows, the Huber weight and the solve keep the weighted residual | `optimize.rs` `add_frame`, `slide.rs` `ingest_ob` |
| gate by age (`GATE2`, `GATE2AGE`, off) | an observation of a point whose age (frames since the estimator created it, `Pt::born`) is at least `GATE2AGE` is gated at `GATE2` instead of `GATE`, in the newest-frame gate (outside the `INITGATE` seconds) and in the gate of the linearization | `config.rs` `gate_at`, `optimize.rs`, `slide.rs` |
| weight by age (`SIG2`, `SIG2AGE`, off) | an observation of a photometric point that is at least `SIG2AGE` frames old when it is made gets its weight `Ob::w` divided by `SIG2` as it joins its frame; gate, Huber, rows and solve all see the changed weight; corner tracks, matcher points and the creating observation keep theirs | `config.rs` `sig2_at`, `optimize.rs` `add_frame` |
| young points at a strike (`STRIKEYOUNG`, off) | a point younger than `STRIKEYOUNG` frames (`Pt::born`) when the newest-frame gate gives it a strike is dropped at that strike; older points follow `STRIKES` | `config.rs` `strike_out`, `optimize.rs` `add_frame` |
| strikes forgiven (`STRIKEHEAL`, off) | a point with strikes judged and kept by the newest-frame gate in `STRIKEHEAL` consecutive judged frames has its strike count set back to 0 (`Brk::heal` holds the run; a strike starts it again) | `optimize.rs` `add_frame` |
| weight after a strike (`SIGSTRIKE`, off) | an observation of a photometric point that has a strike when it is made gets its weight `Ob::w` divided by `SIGSTRIKE` as it joins its frame (with `SIG2` both factors apply) | `config.rs` `sig_strike_at`, `optimize.rs` `add_frame` |
| gate log (`GATELOG=<file>`) | 12 f32 per observation the newest-frame gate judges: frame, point, camera, age, raw observations, rows, residual judged, residual without the matrix, outcome, kind (`core/README.md`); diagnostic only | `gatelog.rs` |
| `REKNOWN` (off) | points kept to be found again take an eliminated scalar as known | `elim.rs`, `photo/mod.rs` |

**Lifted points** (`LIFT=1, 2`; parked, off). With `LIFT=1` a point with rows that is still observed when its host
leaves becomes lifted (`LIFT=2`: at its first rows; `to_lifted`). Its chart is then fixed in the host's body and its
rows are on the 13-vector `l = [x_b, rho, rho v_b, rho g_b, rho b_a]` (`x_b = Ra (u, v, 1) + rho t_c`; the host's
velocity, gravity and accelerometer bias in its body frame), evaluated at the current estimates in every solve. When
its host leaves it is transported to the newest keyframe (`LHOST=1`: the oldest left): `l_old = T l_new + K [d_old;
d_new]`, T from the inertial link between the two hosts, K by central differences (`rehost_lift`, `tlin_of`,
`host_map`). A later observation is a row through the inertial link host to observer (`LROW=1`, `row_map`) or on the
two poses. A lifted point no longer observed goes back to three parameters (`LBACK=1`, `unlift`); one that leaves for
good gives its rows to the dense block (`finish_rows`). `FEJ` and `LFEJ` (0-3) choose where maps, lifted vector and
frame columns are linearized. Refused with the positions of cameras 0 or 1 as states (so with the default's `CAL`;
`cal::setup`), with intrinsics, IMU or time-offset states (`calx::setup`), `LOGRHO` (`main.rs`), historical keyrigs
(`hist_setup`), the row-time model (`pls::setup`) and moved-pose cameras (`timing::setup`); the GPU solve falls back
to the CPU.

Where: `srif/core/src/points.rs`: `Pt`, `Win::obs_res_at` (the observation model), `mature`, `pdev`, `move_origin`;
`srif/core/src/slide.rs`: `Win::ingest_ob`, `Win::rehost`, `process_points`, `reduce_blocks_pm`, `rehost_all_h`;
`srif/core/src/lift.rs`.
Switches: `HOST`, `MATSIG`, `MATMARG`, `INGALL`, `LOGRHO`, `LIFT`, `LHOST`, `LBACK`, `LROW`, `LFEJ`.
More: [BRACKET.md](reports/BRACKET.md); tried.md item 34.

## 5. The inertial side

**State**: 15 scalars per frame; the attitude is a rotation matrix with right perturbations (`nav.rs` `boxplus`,
`boxminus`).

**Factor between two consecutive frames.** The tracks file gives per frame the inertial segments since the previous
one (`dt w a`). `nav::predict` integrates them from the earlier frame's state (midpoint rule: the specific force
rotated with the attitude at the middle of the step); the residual `boxminus(x_b, predict(x_a))` is whitened by the
propagated covariance. That covariance is computed once, when the frame is added, from the noise densities of the
tracks file's `N` line (times `NOISE`, `NA`, `NG`) and the bias walks `BAW` (C 2e-3, S 8.6e-4) and `BGW` (C 2e-4,
S 2.2e-5). The Jacobian is the exact derivative of `predict` (`nav::transition`, unit-tested). A raw factor is
re-integrated at every iteration; it becomes rows when one of its frames is eliminated (section 3).

With the IMU matrices or time offsets as states (section 6) the samples are compensated before the integration and
the factor gets columns on them (`calx.rs` `imu_lin_c`, `transition_cal`); with `td`, `ta` the segments are cut again
from the raw samples (`IMURAW`) whenever the offsets change.

**Pre-integrator option** (`PREINT=1`, off). `nav::predict`, `nav::transition` and `calx::transition_cal` then call
`pre/factor.rs`, which runs VI-BA's pre-integration (the RC port, vendored in `src/pre/`). Each segment is
given to it as a sample stamped at the segment's end, so its zero-order hold integrates every segment with its own
value over its own interval, by a closed-form step for constant rate and specific force (series at small angles).
The deltas are taken at the first state's biases: `R1 = R0 dR`, `v1 = v0 + g T + R0 dv`,
`p1 = p0 + v0 T + g T^2/2 + R0 dp`. Noise: one variance per sample (noise density squared over the longest segment
of the interval), the port's 9 x 9 covariance of the deltas mapped to the second state, plus the bias walks. The
Earth's rate is taken as part of the gyro bias at the first state's attitude. The fields `gs g2 ao gn an` act through
the port's compensation of each sample, with its analytic Jacobians. `PRESEG=zoh` and `PRETD` act where segments are
cut from the raw samples (`IMURAW`; `calx.rs` `slice_at`), with or without `PREINT`: each segment carries the raw
sample that ends it instead of the interpolated value at its middle; `PRETD` (ms) is added to `td`, shifting all
sample times. Parity with the default integrator at about +10 % time ([preintegration.md](reports/preintegration.md)).

Where: `srif/core/src/nav.rs`: `predict`, `transition`, `Inertial`; `srif/core/src/points.rs`: `Win::imu_lin`,
`imu_res`, `linv_of`; `srif/core/src/optimize.rs` `add_frame`; `srif/core/src/slide.rs` `ingest_imu`;
`srif/core/src/pre/factor.rs`.
Switches: `GRAVITY` (S 9.806 on LaMAria), `BAW`, `BGW`, `NOISE`, `NA`, `NG`, `PREINT`, `PRESEG`, `PRETD`, `IMURAW`.
More: [preintegration.md](reports/preintegration.md), [imu_integration.md](reports/imu_integration.md).

## 6. The calibration model

Calibration parameters are the first dense columns, each with a prior and a random walk; the walk is applied to the
dense block at every frame (`cal_walk`: a new copy tied to the old one, the old one eliminated exactly). `CAL` lists
them by token (S `r0t0r1t1`; P `r0t0r1t1i0i1gm`):

| token | state | prior, walk (C) | where |
|---|---|---|---|
| `r<k>`, `t<k>` | rotation and position of camera k in the body (`Rc = Rc0 Exp(theta)`, `tc = tc0 + tau`) | `CALROT` 3.49 mrad, `CALTR` 0.4 mm (cameras 2+: 5 mrad, 1 mm); `CALROTRW` 3.16e-3 mrad, `CALTRRW` 1.75e-2 mm per sqrt(s) | `cal.rs` |
| `i<k>` | intrinsics of camera k as a shift of the observation, `z(K0 + dK) = z(K0) + Gz dK` (`Gz` at the predicted position); `CALINT` picks them (C all, P `f`: focal length) | `CALINP` (C 1, P 0.5 px), `CALIND` 1e-3 | `calx.rs` |
| `gm`, `am` | gyroscope matrix (9), accelerometer matrix (6, upper triangular) on top of the factory rectification | `CALGSC`, `CALSC` 1e-3; `CALNO` (C 3.49e-3, P 3e-4) | `calx.rs` |
| `td`, `ta` | time offsets of the gyroscope and accelerometer samples (need the raw samples) | `CALTD`, `CALTA` 1 ms | `calx.rs` |
| `oc<k>`, `ro<k>` | time offset and readout of a timed camera (section 10) | `CAM<k>_OFFSIG` 2 ms, `CAM<k>_ROSIG` 0.5 ms | `calx.rs`, `timing.rs` |
| `gs g2 ao gn an` | further IMU fields, with `PREINT=1` only (`ao` refused with `gm`, `am`) | `CALGS` ... | `calx.rs` |

The defaults are VI-BA's (`srif/models/src/priors.rs`). The camera columns are local columns of the points; the IMU
columns reach the points only through the dense block.

**Safe start** (P: `CALHOLD=2 CALHOLDBG=5e-4 CALOPEN=60 CALFCPL=.07 CALFCPLRW=2e-4`). It applies to the states of
`calx.rs` (intrinsics, IMU matrices, time states); the extrinsics have their prior from the first frame.

1. **Hold**: the states start at the factory values with prior sigma / 1000 (`cal::setup`).
2. **Release**: after at least `CALHOLD` seconds, once the gyroscope bias of the solved frames has moved by less
   than `CALHOLDBG` rad/s over the last second (`CalX::bg_settled`; at most `CALHOLDMAX`, 30 s), they get back
   `CALOPEN0` (0.1) times their prior sigma (`cal_inflate`).
3. **Opening**: over the next `CALOPEN` seconds the rest of the prior variance is added through a larger walk
   (`w_open`, used by `cal_walk`).
4. **Focal coupling**: `CALFCPL` gives the difference of the two focal lengths its own prior (px) and walk.

The clock starts at the first solved frame (section 7). Measured: turn test 0.505 -> 0.198 deg
([calibration_thermal.md](reports/calibration_thermal.md); tried.md item 3).

**Thermal table** (`CALMEAN=<file>`, `CALMEANHOLD=1`; off): the states follow a precomputed mean over time and their
priors hold for the deviation; equivalent to no table within the spread (tried.md item 16). Also: `CALRESET`,
`CALPIN`, `CALSET` (extrinsics from a file), `CALFEM<k>` (6 x 6 extrinsics prior from the glasses' deformation
model), `STATELOG` (per-frame states), `CALCOVN`, `RESCORR` (the printed sigmas are several times too small on real
data because residuals are correlated from frame to frame).

Where: `srif/core/src/cal.rs`: `setup`, `Brk::cal_walk`; `srif/core/src/calx.rs`: `setup`, `setup_start`,
`CalX::bg_settled`, `Brk::cal_inflate`, `imu_lin_c`, `intr_new`, `report`; `srif/core/src/optimize.rs` `add_frame`
(hold, release, opening); `srif/models` (camera models with intrinsics Jacobians, IMU model, priors).
More: [calibration_thermal.md](reports/calibration_thermal.md), [consolidation.md](reports/consolidation.md) section 4.

## 7. Initialization of the state

**First frame**: the state of the tracks file's `I` line (attitude from the accelerometer, `srif-track init-att`)
with the prior of section 3. `START=n` starts at frame n (attitude from the samples around it, `start::att_at`).

**Start alignment** (S: `VIA=10 VIAT=5 VIAFIT=5 VIARULE=2`; C off). For the first `VIA` frames nothing is solved or
gated and the photometric front end waits: the frames are inertial predictions and the corner tracks are collected.
At frame `VIA` (11 frames) `Brk::via` finds the velocity `v0` and the tilt change of the first frame that best
explain the corner tracks, every track at its best inverse distance:

1. direction from the first 5 frames (at rest and 26 unit directions, then Gauss-Newton on `v0`);
2. speed and tilt on all frames (speeds along that direction times tilt changes up to 8 deg, then Gauss-Newton on
   the 5 numbers from the best candidate at rest and the best overall; priors `VIAVEL0` 2 m/s, `VIATILT0` 0.05 rad);
3. tests: fit (median per-track rms below `VIAFIT` sigma), parallax (median inverse distance x baseline at least
   `VIAPAR`, 0.03 rad), scale (the cost at 0.6 and 1.6 times the speed worse by `VIASCALE`, 20 %).

On acceptance the frames are set from `v0` and the tilt, and the first frame's velocity prior is centred on `v0` and
widened to the alignment's scale uncertainty (`via_prior`). A refused alignment is tried again every `VIASTEP` (5)
frames up to `VIAMAX` (19).

**Start rules** (`VIARULE`). Rule 1: start at rest only with little parallax and (a slow fit or a quiet
accelerometer); otherwise refuse while the grace time lasts, and at its end take the candidate with a wide prior.
Rule 2 (S) adds a speed bound `VIAVMAX` (3 m/s) and keeps the plausible candidates refused earlier from the same
first frame for the end of the grace time (`via_pool`, `via_fallback`).

**Grace time** (`VIAT=5`). When every attempt from one first frame is refused, `main.rs` starts the whole run again
`VIABASE` (10) frames later, while its last attempt still ends within `VIAT` seconds of the original first frame.
No pose is written before the first solved frame. **Safety net** (`VIASN=s`, C off; P `VIASN=10`): a speed above `VIASNV` (4 m/s)
within s seconds of the filter's start restarts the run from that frame (new estimator, alignment and grace time)
and drops what the segment wrote, so the trajectory begins later. It is repeated until a start holds; `VIASNK` > 0
bounds the restarts of one segment (default 0: no limit). **Late start** (`STARTWARN=s`, 10; 0: off): when the start
that holds gives a first pose more than s seconds after the run's first frame, a three-line banner `WARNING: ...`
on stderr gives the delay and the number of restarts (grace time, safety net). It is printed once the start can no
longer be undone (the `VIASN` window has passed, or the run ended), and the segment file below is then written too.

**Restart after a divergence** (`DIVV=v`, off). After the `VIASN` window of a segment (at any time without
`VIASN`), a filter speed above v m/s or a non-finite state at frame i ends the segment:

1. last healthy frame h: the last frame before i with a speed of at most `DIVOK` (v / 2), moved `DIVBACK` (5 s)
   earlier; never before the segment's first pose, never more than `DIVHOLD` (60 s) before i (then the frame at
   i - `DIVHOLD`, said in the log). The poses after h are removed: while `DIVV` is on, the last `DIVHOLD` seconds
   of trajectory lines (and all of a segment whose `VIASN` window is open) are held back and can still be removed;
2. the run starts again from frame i (`RESTART_CODE`: new `Brk`, alignment, grace time; the `VIASN` window applies
   to the new segment, and its discarded starts are dropped as above while earlier segments keep their poses), at
   most `DIVK` (50) times; after that the stop at |p| > 1e5 is the last resort;
3. splice: the new segment is written in the frame of the trajectory so far by a rotation about the vertical and a
   translation, constant for the segment. Its first pose goes to the position of the pose at h (the motion during
   the gap is unknown and not filled in); its yaw is that of the attitude at h carried to its first frame with the
   gyroscope samples less the gyroscope bias at h (and less the Earth's rate when that is modelled). Both worlds are
   gravity aligned, so yaw and translation are the only free quantities (`restart::best_yaw`: the rotation about z
   of largest trace); the tilt left between the two attitudes is logged and flagged above 3 deg. A later segment
   splices onto the spliced trajectory the same way.

Log lines `DIV: ...` per event and a summary at the end (segments, poses kept and removed, total gap). The segment
file `<trajectory>.seg` (with `DIVV`, `TRKLOST` or `TRKPTS`, or after a late-start warning): a comment header, a line `# start ...`
(frame, delay, restarts before it) and one line per segment (first and last pose, yaw and translation, tilt at the
splice, poses kept and removed, how it ended, the gap to the next one). The per-run files that are made again at
every restart (`STATELOG`, `FRAMETIMES`, `RTS`) cover only the last segment.

Both speed tests assume a walking carrier: a healthy filter stays well below `VIASNV` and `DIVV`, a diverging one
passes them within seconds. They are not suited to a platform that moves fast (a vehicle); there the thresholds
would have to be set for its speeds, or the rules left off.

**Tracking lost** (`TRKLOST=share`, off). A restart rule without a speed test. What announces a failure, at a wrong
start and at a divergence later alike, is that the corner tracks (tracked without the estimator) stop fitting: the
newest-frame gate rejects most of them for many seconds. Per solved frame q is the share of the corner tracks the gate
rejects (outcome 1 or 2 of the gate log; the value of the health log), when at least `TRKMIN` (20) were judged; else
the share of all judged observations, when at least `TRKMIN` were judged; else 1 (nothing to judge). Frames in which
the gate did not run are left out. Tracking is lost at frame i when the median of q over the frames of the last
`TRKWIN` (5) s exceeds the share; the window lies after the first `TRKSTART` (5) s from the frame the filter started
at in the segment, so the earliest declaration is `TRKSTART + TRKWIN` s after a start, and its frames must span at
least 80 % of `TRKWIN`. The median makes the rule indifferent to single bad frames (a blur, a burst of rejections
after a turn).

1. within `TRKSN` (15) s of the filter's start: the start was not held. It is discarded as the safety net discards
   one (the segment's lines dropped, the run started again from frame i, counted with the start's restarts in the
   banner and the segment file, bounded by `VIASNK`); the segment's lines are held back for its first `TRKSN` s;
2. later: the segment ends as at a divergence, but its last kept frame h is the frame `TRKBACK` (1) s before the
   window's first frame (never before the segment's first pose): the rejections began at about the window's start,
   a little before the median passed the share. The poses after h are removed, the run starts again from frame i
   and the new segment is spliced on as above; the restarts count against `DIVK` with those of `DIVV`. Lines are held
   back for the longer of `TRKWIN + TRKBACK + 1` s and `DIVHOLD` (with `DIVV`).

**Tracking lost, points** (`TRKPTS=N`, C off; P `TRKPTS=10`). A second criterion for the same restart: a healthy filter keeps
points that have been tracked for a while and sit at a finite distance; a wrong start or a runaway keeps almost none,
also once its residuals look normal again. Per solved frame n_fin is the number of points kept in the newest frame
(after its gate), at least `HLAGE` (10) frames old, with a depth and a valid inverse distance of at least `HLRHO`
(0.01 1/m): the n_fin of the health log (`healthlog::n_fin`, the count `healthlog::geom` reports), computed for the
rule with or without the log. Tracking is lost at frame i when n_fin < N at every solved frame of the last
`TRKPTSWIN` (3) s; the window obeys the conventions above (after the first `TRKSTART` s from the filter's start in
the segment, its frames spanning at least 80 % of `TRKPTSWIN`), and a declaration is followed as above: within
`TRKSN` s the start is discarded, later the segment ends. Requiring every frame of the window (not a median) keeps
single frames with few points (a turn, a blur) from adding up to a declaration; but it also means that a count that
comes back to N or a little above for a few frames restarts the window, so the window can begin seconds after the
counts collapsed. After a loss mid-run h is therefore placed from the start of the low stretch, found with a higher
level: from the window's first frame the rule walks back over the segment's solved frames while n_fin <
`TRKPTSOK` (3 x N; at least N), at most `TRKPTSLOOK` (10) s and never before the frame the filter started at. The
earliest frame reached is L (the window's first frame when the frame before it is already at or above `TRKPTSOK`),
and h is the frame `TRKBACK` s before L (`restart::trk_pts_low_start`, then `trk_choose_h` with L's time); the
log line of the loss gives L next to the window's first frame. `TRKPTSLOOK=0` places h from the window's first
frame. The declaration and a start not held are not affected. `TRKLOST` and `TRKPTS` can be on alone or together;
lines are held back for the longer of `DIVHOLD` (with `DIVV`) and W + `TRKBACK` + 1 s, W the longest reach of the
rules that are on (`TRKWIN`; `TRKPTSWIN + TRKPTSLOOK`), so that h is still held when it is chosen (were it not, h
would be the oldest pose of the segment still held). The rule does not need the gate.
It assumes a scene with points within 1 / `HLRHO` of the camera; a recording that stays for seconds without such
points (open spaces, a platform that moves fast) will be cut there.
`TRKPTSWINRUN=s` (off) gives the loss mid-run a window of its own (`TrkCfg::pts_win_at`): at a frame later than
`TRKSN` s after the filter's start in the segment the rule asks for the last s seconds instead of `TRKPTSWIN`; a
start not held is declared as before, and the values kept and the lines held cover the longer window. On a vehicle
the count sits near N for seconds at a time (points seen through a window are passed within a second; a look into
the cabin shows none), and whether a 3 s window fires is then decided by single frames; a longer window lets the
filter go on through such a stretch. It is not the default: what the filter gives through the stretch has to be
better than the bridge that would replace it, which on a vehicle it need not be.

`VIAHAND=s` (off) lets a segment lost mid-run hand its velocity to the starts after it (`restart::dead_reckon`,
`start::Hand`): the state of its last kept pose, dead-reckoned by the inertial samples to a start's first frame,
gives the body velocity with a standard deviation that grows with the time since. The start's tests are those of a
carrier on foot (a speed bound, rest when there is little parallax, the safety net's speed), and on a vehicle each
of them fails in its own way: the true velocity is refused, and a view of the cabin gives a start at rest that
holds in the cabin's frame. The handed velocity is used only while it says faster than a person walks (so a loss
on foot starts again as without it), and then it replaces those tests: no start at rest, candidates must agree
with it, and at the end of the grace time it is the start's velocity. It does not make tracking on a vehicle good;
it keeps the start from being wrong there.

On a vehicle the bridge's ends need the same care (`core/README.md`, "An end on a vehicle"): the speed and the
gyroscope bias of an end that moves faster than a person walks are estimates, not exact conditions (`BRGENDV`,
`BRGENDBG`). A second switch, which replaces the barometer of such an end by the barometer of the segment's slow
lines carried to the end (`BRGBAROV`), was not supported by the tests and stays off.

The rules are tested in the order `VIASN`, `DIVV`, `TRKLOST`, `TRKPTS`; the first that fires at a frame acts. Log
lines `TRKLOST: ...` and `TRKPTS: ...` (parameters, declarations, summary; with both on the summary is
`TRKLOST+TRKPTS: done` with the counts per rule); in the segment file such a segment ends `lost`, with i in
`div_frame` and in `div_speed` the window's median share (`TRKLOST`) or its largest n_fin (`TRKPTS`); with `TRKPTS`
on every segment line has a 14th column `lost_by` after `gap_s` (`share`, `points`, `-` for the other ends) and the
`# start` line counts the start's restarts per rule. The gate statistics are computed for `TRKLOST` with or without
the health log; it needs `GATEMODE=1`. That rule assumes that a healthy filter keeps most of the corner tracks; the
threshold is a property of the scene and the tracker as much as of the filter.

**Start at rest fix** (`RESTPH=1`; C off, P on). After a start at rest, the photometric front end makes and follows no
points until a frame's samples show motion (rate minus gyro bias above `RESTW` 0.25 rad/s, or accelerometer sd
above `RESTA` 0.5 m/s2; at most `RESTMAX` 10 s): points made at rest have no parallax for their depth. On
sequence_4_2 they made the run diverge; with the fix it runs to the end
([lowlight/nightfix_study/nt_status.txt](reports/lowlight/nightfix_study/nt_status.txt)). Corner tracks are used as before.

**Order of the two start procedures.** Both act in `add_frame`: the calibration start before the prediction, the
alignment after the new points and before the solve. The calibration clock is held at the newest frame while the
alignment is pending, so the hold of section 6 counts from the first solved frame (`CALT0=1`: from the first
frame).

Measured: 35 of 189 starts ran away before the alignment, 0 of 191 with it ([startup.md](reports/startup.md); tried.md item 1).

Where: `srif/core/src/start.rs`: `via`, `via_gn`, `via_cost`, `via_depth`, `via_set`, `via_prior`, `via_fallback`,
`rest_hold_on`, `rest_hold_step`, `att_at`, `back_fill`; `srif/core/src/optimize.rs` `add_frame` (`via_state`);
`srif/core/src/main.rs` (`RESTART_CODE`, `Carry`, held trajectory lines, the `VIASN`, `DIVV`, `TRKLOST` and `TRKPTS` tests);
`srif/core/src/restart.rs` (`Traj`: the trajectory across restarts, `choose_h`, `propagate_att`, `best_yaw`, `splice`,
the segment file; `TrkCfg`, `trk_q`, `trk_test`, `trk_pts_test`, `trk_pts_low_start`, `trk_start_not_held`, `trk_choose_h`, `Traj::lose`).
Switches: `VIA`, `VIAT`, `VIAFIT`, `VIARULE`, `VIASTEP`, `VIAMAX`, `VIABASE`, `VIAPAR`, `VIASCALE`, `VIAVMAX`,
`VIASN`, `VIASNV`, `VIASNK`, `STARTWARN`, `DIVV`, `DIVOK`, `DIVBACK`, `DIVHOLD`, `DIVK`, `TRKLOST`, `TRKMIN`,
`TRKWIN`, `TRKPTS`, `TRKPTSWIN`, `TRKPTSOK`, `TRKPTSLOOK`, `TRKSTART`, `TRKSN`, `TRKBACK`, `RESTPH`, `START`;
diagnostics `VIADBG`, `VIADIAG`, `STDIAG`; not recommended `STILL`, `VINIT`, `PHSTART`.
More: [startup.md](reports/startup.md) sections 4, 10, 11; [init_survey.md](reports/init_survey.md).

## 8. The photometric front end

**What it does** (`PHOTO=1`, S; `2`: instead of the corner tracks). Next to the corner tracks the estimator makes and
follows its own points by aligning intensity templates. A photometric observation is an ordinary `Ob` with scalar
weight `PHW` (1), its point an ordinary point (identifiers after those of the corner tracks), and gating and strikes
are the estimator's. Per frame, from the inertially predicted state (`Photo::track`, called by `add_frame`):

1. **Images** from the PNG folders of `PHDIR` or, with `PHVRS=<file.vrs>` (feature `vrs`), from the recording;
   square root of the intensities (`PHGAMMA`); a pyramid of `PHLEV` (2) levels; the next frame's images are decoded
   in the background (`PHPRE`).
2. **Live points**: each point's 5 x 5 template (`PHR=2`, one per level of its host image) is aligned from the place
   the estimator predicts (with the row-time model: the frame's pose at that row, `PLSFE`), warped by the 2 x 2 map
   of two nearby rays; Gauss-Newton on the translation with an intensity gain, coarse to fine. Accepted when the
   normalized correlation is at least `PHZ` (0.75), the result within `PHMAXD` (8 px) of the prediction, and the
   gradient matrix not degenerate. In parallel over the points, merged in identifier order.
3. **Stereo**: the point is also observed in the other camera (`PHSTEREO=1`); a point lost in its host camera is
   looked for in the other one once its depth is known (`PHXFOLLOW`, S 1).
4. **New points**: one candidate per free cell of a grid (`PHCELL` 10 px; the strongest gradient above the median
   plus `PHGRAD`), up to `PHN` per host camera (C 600; S 250 LaMAria, 350 TUM-VI) in `PHCAMS` cameras (S 2 on
   LaMAria). A stereo search along the epipolar curve of the other camera gives the depth (`stereo_init_c`; match
   correlation `PHSZ` 0.9, ambiguity margin `PHSU`); without a match the point is searched along its epipolar curve in
   later frames for `PHTRACE` (5) frames. Caps: far points `PHFAR` (S 0.2), corner-like only `PHCORN` (S 0.1).
5. **After the solve** (`photo_after`): far points above `SKYEL` deg of elevation are dropped (S 3; P -100, which
   switches it off: in the Aria profile the sky is left to the label maps when they are given; clouds move), the
   host pose of new points is set at the solved state, and the observation log is written (`OBSLOG`: one line
   `frame id cam px py kind r00 r01 r11` per observation of the newest frame; R is the upper-triangular square
   root of the alignment's Hessian per unit intensity variance in the pixel axes of that image, `0 0 0` for an
   observation without an alignment; `photo/mod.rs`, `OBS_H`).

**Semantic masks** (`SEMMASK=<file>`, off by default; `photo/sem.rs`). A separate tool writes, for some frames and per
camera, a low-resolution map of class ids of the raw image (other, sky, person, animal, vehicle, vegetation, water).
At a frame with a map of camera c (time within 5 ms), every point that camera c observes in a cell of a killed class
(`SEMKILL`, default sky, person, animal) is dropped, whatever its state, with the sky rule's mechanism without its
conditions: the identifier goes to `dead`, its observations leave every frame of the window and the front end forgets
its track; a point kept for re-acquisition or held by a keyrig is removed. Unlike the sky rule this happens before the
frame's solve (`sem_frame`, called by `add_frame` after step 4), so the dropped observations never enter it; the
candidates of new points of that frame in killed cells are refused in step 4. Refused with the front end on the GPU.

`SEMSHORT=<list>` (off; needs `SEMMASK`) keeps tracks short on the classes listed instead of dropping them: a point
that drifts slowly (a cloud) must not be held as one landmark for long, but over a few frames its observations are a
good reference for the rotation. In step 4, at a frame with a map, a point observed in a cell of a listed class is
labelled (and loses the label when all its observations there are in other classes). A labelled point whose track
spans `SEMSHORTAGE` frames (default 10, from the frame of its first observation by the front end, probation
included) is cut: its observation of this frame is its last, and at the start of the next frame it ends as a lost track
ends (template dropped, `last_fr` the cut frame, identifier dead), so its observations in the window are used as those
of any ended track. In the same frame a successor with a new identifier is made at the cut point's pixel by the checks
of a new-point candidate, without the occupancy, corner and cap rules, and labelled in turn: a chain of short
landmarks, each sharing its first frame with the previous one's last. Labelled points are never made dormant, so they
never become kept, keyrig or re-hosted points. The listed classes are not killed and their candidates not refused.

`SEMSKYRHO=<rho>` (off; needs `SEMMASK`, not with `SEMSHORT` on the sky) narrows the kill of the sky class to far
points: many points labelled sky are corners of buildings or lamps seen against it and give good parallax. A point in
a sky cell is dropped only if the estimator already has it, its track is at least `SEMSKYAGE` frames old (default 20)
and the absolute value of its inverse distance (the inverse depth along the optical axis of the camera its chart is
anchored to) is at most `rho`; otherwise it stays an ordinary point. Candidates in sky cells are then not refused.
`SEMSKYIN=<px>` (off; with `SEMSKYRHO`) splits the sky of every map when the file is read: a sky cell with only sky
within px raw pixels (the grid's border and the image's dark rim do not count) is the inside of the sky, and points
there are dropped and candidates refused outright; the rest of the sky, its edge against roofs, wires and lamps, is
judged as `SEMSKYRHO` has it. `SEMDELAY=<n>` (off) models a labelling network that runs beside the estimator and
needs n frames per image: the map of the k-th camera of a map frame F arrives at frame F + (k + 1) n; the raw pixels
of F's observations are kept until then, judged with the points' state of the arrival frame, and the points to drop
are dropped then; no candidate is refused in this mode.
`SEMSTART=<n>` (off) keeps the rule away from the filter's start: a map frame F is acted on only when the filter has
started at a frame S before F (its first solved frame: the alignment's frame with `VIA`, whose hook runs before the
alignment) and F >= S + n; any other map frame is skipped whole (nothing dropped, judged, refused or remembered, so its
records are never applied). A point removed while the alignment is pending changes the visual-inertial alignment
itself. The decision is taken at the map frame in every mode, the same from a file and live (a skipped map frame is not
submitted), so the deterministic live mode still equals the file with `SEMDELAY`.
`SEMLOG=<file>` (diagnostic, no effect on the estimate) writes one line per observation of each map frame before any
drop, with its class, the point's inverse distance and age, and the measured parallax and baseline to its host view.
`SEMLIVE=<command>` (off; `photo/sem_live.rs`) computes the maps while the estimator runs, with the same mechanism as
`SEMDELAY`: one child process (the label-map server, started as `sh -c <command>`), owned by one worker thread that
writes requests to its stdin and reads records from its stdout, and two channels between the worker and the
estimator's thread, which never touches the pipes. At a map frame (every `SEMEVERY`-th frame by index, default 20) the
raw pixels of the frame's observations are remembered as `SEMDELAY` remembers them, and the frame's two 8-bit images
are sent to the worker (taken from the front end's images of the frame). A record is applied, to the remembered
observations of its map frame with the points' state of the frame it is applied at, either exactly at F + (k + 1) n
with `SEMDELAY=n` (the estimator blocks there if the record is late; the outcome equals that of the same maps read
from a file with `SEMDELAY`), or, without it, at the first frame after it arrives (a map frame is skipped while the
worker is busy; the outcome depends on the timing). `SEMSAVE` writes the records received to a file for later
`SEMMASK` runs.
The Aria profile (P) sets `SEMKILL=1,2,3,6 SEMSKYRHO=0.005 SEMSKYAGE=10 SEMSKYIN=10`; without `SEMMASK` (given by
`run_profile.sh` from `SRIF_SEM=<dir>` when `<dir>/<seq>.sem` exists) or `SEMLIVE` (from `SRIF_SEMLIVE`) these have
no effect.

**Cross-blurred alignment** (`PHXBLUR=1`, C off; P `PHXBLUR=3`, the linear common blur, where the recording has
exposures: `RP_NEEDS_EXPO`). In low light the image of a point is smeared by the rotation during
the exposure, differently in the host image (where the template was taken) and in the target image. When the two
smear segments differ by more than `PHXBMIN` (0.75 px), the level-0 alignment compares the template (from a stored
patch with margin `PHXBM`) averaged along the target's smear segment against the image averaged along the host's,
so both sides carry both blurs (`PHXBN` samples per segment). The segments are the image motion of the frame's
gyroscope rotation over the exposure (`pls.rs` `XbSh`, `smear_seg`): from the row-time model's data when it is on,
else from the exposures and gyroscope rates loaded for `PHXBLUR` alone (`xb_setup`; without exposures, `cam<k>/expo.csv`,
the run stops at start); only in the SLAM cameras. Measured: night +3.4 points of official score, the size of the run-to-run spread
([low_light_execution.md](reports/low_light_execution.md)). `PHXBLUR=2` smears each side only with what it lacks of
the smallest common blur in the second moments (`xblur_extra`); `PHXBLUR=3` with what it lacks of the linear common
blur, segment lengths adding (`xblur_linear`: h the host's segment, t the target's with the sign that makes t . h >= 0, the common part c the projection
of the shorter one onto the bisector of the two, extras k (t - c) on the template and k (h - c) on the image,
k = `PHXBK` in (0, 1], default 1).

**Alignment log** (`LPALOG=<file>`, `LPALOGN` 5): 20 f32 per alignment of every n-th frame (outcome, correlation,
gradient matrix, pixel, Jacobian to estimator coordinates). Diagnostic only.

Where: `srif/core/src/photo/mod.rs`: `Opts` (every switch with its C default), `photo_setup`, `photo_track`,
`photo_after`; `srif/core/src/photo/track.rs`: `View::obs` (one alignment), `stereo_init_c`, `Photo::track`,
`reacquire`, `realign`; `srif/core/src/photo/align.rs`: `make_template`, `align`, `align_xblur`, `sqrt_info`;
`photo/img.rs`, `photo/cand.rs`, `photo/lplog.rs` (same directory).
Switches: `PHOTO`, `PHN`, `PHCAMS`, `PHSTEREO`, `PHXFOLLOW`, `PHLEV`, `PHZ`, `PHMAXD`, `PHMAXR`, `PHFAR`, `PHCORN`,
`PHSML`, `PHMIN`, `SKYEL`, `PHRELIN` (realign after the solve, off), `PHXBLUR`, `LPALOG`, `OBSLOG`, `PHVRS`, `SEMMASK`,
`SEMKILL`, `SEMSHORT`, `SEMSHORTAGE`, `SEMSKYRHO`, `SEMSKYAGE`, `SEMSKYIN`, `SEMDELAY`, `SEMSTART`, `SEMLIVE`, `SEMEVERY`,
`SEMSAVE`, `SEMLOG`.
More: [frontend.md](reports/frontend.md), [low_light_execution.md](reports/low_light_execution.md), `srif/vrs/README.md`.

## 9. Re-acquisition: historical keyrigs

**What it does** (P: `HIST=1 HISTGATE=20`; C off). When the keyframe is eliminated, its 6 pose scalars can stay in the
dense block as a historical keyrig, with everything the block holds on them (the inertial chain to the window, to
first order); its velocity and biases go as usual. The points it hosted that are no longer observed stay hosted in
it, in a chart fixed to its body, with rows on the point (and on the camera calibration) only. An observation of such
a point is then a raw factor
between the new frame, the point and the keyrig: after a turn made in place it ties the frames after the turn to the
keyrig before it.

1. **Keeping** (`hist_mark`, every slide): a point that would be removed is kept if its rows determine it well
   enough (`HISTSIGB`, `HISTSIGR`) and, with the front end, its template is kept.
2. **Anchoring** (`hist_anchor_all`, when a new keyframe is made): each kept point hosted in an older keyframe of the
   window moves to a chart fixed to that keyframe's body. With `HISTANCH=1` (C) its rows are made again from that
   keyframe's own stored observations of it (`hist_anchor_k`): bearing and inverse distance from the stereo pair
   (one camera: the bearing from it, the inverse distance at its present value with relative sd `HISTRHOSD`, 0.2);
   rows on the point and the camera calibration columns, zero residual at the present estimates, no pose columns.
   `HISTANCH=2` (`hist_anchor`) carries the point's rows to the new chart and replaces them by rows on the point
   alone with the marginal covariance `R'^-1 (I + C' S C'^T) R'^-T`, S the covariance of the dense variables from
   the normal equations of the whole window. `HISTANCH=0` cuts all other dense columns. A point whose bearing sd
   exceeds `HISTSIGB` (0.01 rad) or relative inverse-distance sd `HISTSIGR` (1) is removed.
3. **Adoption** (`hist_wants`, `hist_adopt`): a leaving keyframe with at least `HISTMINP` (8) anchored points becomes
   a keyrig, unless one of the same cell stands (`HISTCELL` 45 deg of yaw, within `HISTRAD` 2 m); it keeps the best
   `HISTPMAX` (60) points by the determinant of their rows.
4. **Thinning** (`hist_manage`): keyrigs older than `HISTAGE` (120 s), farther than `HISTFAR` (10 m) or without
   points are eliminated with `POL`; beyond `HISTN` (8) the most redundant one goes.
5. **Finding again**: with `HIST=1` the front end keeps the templates of lost points that have rows (`REACQ=0` is
   turned into its plain-alignment mode 2) and aligns a keyrig's point from its predicted place, up to `HISTMAXD`
   (12 px) away. The points found in a frame must agree on a common offset from their predictions (at least
   `HISTNMIN` 5, within `HISTCONS` 3 px of the median): a heading error moves them together.
6. **Gate**: a keyrig point is exempt from the gate for `HISTGATE` frames after it is found again (`HISTGATE=0`:
   never gated); the disagreement after a turn is the information.

**Kept points of keyframes that are not adopted** (`HISTREHOST=1`, off by default). Without it they are removed
with their keyframe. With it they stay with their own block `[R | C | d]` and change host with the other points
(`rehost_all_h`), as the kept points of `REACQ=2` without keyrigs do, while they wait to be found again. Since a
replaced block cannot be given back, the anchoring of step 2 is moved to the moment the keyframe leaves
(`hist_wants_rh`): the cell rule first, then `hist_anchor_k` on copies of its kept points; the copies are taken only
when at least `HISTMINP` succeed and the keyframe is adopted. The front end tries a waiting point like a keyrig's
point; the consensus of step 5 is taken per group of points kept in the same keyframe (`group_consensus`). A point
found again is an ordinary point (no gate exemption) and may be kept, anchored and adopted again later. Limits
(`hist_rk_limits`, every slide): `HISTREAGE` seconds without an observation, `HISTFAR` from the keyframe it was kept
in, the keep test on its present rows, its template; at most `HISTREMAX` (the longest unseen go). Such a point is
touched by every approximate elimination and change of host that touches its columns, like any point with a block.

**Identification with a live point** (`HISTID=1`, off by default). The plain alignment of step 5 starts at the
prediction and so finds a keyrig's point only while the drift since its loss is small. Meanwhile the front end often
makes a new point on the same patch. With the switch, a dormant point of a keyrig that the plain alignment did not
find in a frame (same eligibility: age since the loss, viewing direction and distance) is tried at the pixels of live
points of the same camera that were born after its loss and lie within `HISTIDR` (20 px) of its prediction, nearest
first, at most `HISTIDK` (2) per point and frame: its own template and warp, aligned from the live point's pixel, must
pass the usual tests and end within `HISTIDD` (1.5 px) of that pixel. The pair must pass in `HISTIDN` (3) consecutive
frames with its offset from the prediction within `HISTIDS` (2 px) of the offset at its first frame (the live point's
motion over these frames tests the 3D place); the pending pair is kept in the front end's state of the dormant point
(`PPt::idp`, `id_step`) and starts again when a frame fails, the live point is lost, or another live point passes
first. Then the dormant point counts as found at the aligned pixel and enters the consensus of step 5 with the plain
finds; a live point that reached two dormant points in one frame goes to the one aligned nearest to it
(`id_resolve`). When the consensus accepts it, the dormant point gets its observation as any found keyrig point, and
the live point is retired in the same frame as a lost point that is not kept (`Photo::drop_pt`: no observation in
this frame, not kept for a keyrig; its earlier rows stay until their frames leave). The live point's earlier
observations are not moved onto the old point. Points of `HISTREHOST` take no part. The alignments run on the CPU;
refused with the front end on the GPU. `HISTIDLOG=<file>`: one line per pair that reached the persistence, with the consensus's outcome.

Measured: turn test 0.184 -> 0.085 / 0.070 deg, +22 % time per frame ([reacquisition.md](reports/reacquisition.md); tried.md item 6).
`srif spin` simulates it (section 15). Refused with lifted points and on the GPU (`hist_setup`). The front-end side
is in `photo/track.rs` (`Photo::track`, `reacquire`).

Where: `srif/core/src/hist.rs`: `hist_setup`, `hist_mark`, `hist_anchor_all`, `hist_anchor_k`, `hist_anchor`,
`hist_wants`, `hist_adopt`, `hist_manage`, `hist_seen_again`; `srif/core/src/optimize.rs` `add_frame` (points seen again, gate
exemption); `srif/core/src/photo/track.rs` `Photo::track` (the consensus).
Switches: `HIST`, `HISTN`, `HISTCELL`, `HISTRAD`, `HISTGATE`, `HISTAGE`, `HISTFAR`, `HISTMINP`, `HISTPMAX`,
`HISTANCH`, `HISTRHOSD`, `HISTSIGB`, `HISTSIGR`, `HISTGAPMIN`, `HISTMAXD`, `HISTREHOST`, `HISTREAGE`, `HISTREMAX`,
`HISTID`, `HISTIDR`, `HISTIDK`, `HISTIDD`, `HISTIDN`, `HISTIDS`, `HISTIDLOG`; `REACQ=2` alone: kept points re-hosted without keyrigs.
More: [reacquisition.md](reports/reacquisition.md).

## 10. Sensor timing

Two mechanisms give an observation a time other than its frame's stamp.

**Parasitic light row time of the SLAM cameras** (P: `PLS=1 PLSINT=1 PLSROW=19.0 PLST0=0.35 PLST01=0.35 PLSEPS=89
PLSEPS1=89 PLSSMEARP=0.8 PLSSMEAR=5`, only where `$PHDIR/cam0/expo.csv` and `cam1/expo.csv` exist). The Aria SLAM
sensor keeps collecting light after its global shutter closes, until its row is read, so what row y shows is later
than the stamp by

    D(y, t_e) = eps w (t_e + w) / 2 / (t_e + eps w),   w = t0 + y t_row

(exposure `t_e`, sensitivity `eps` = 1/89, gap `t0` = 0.35 ms, row time 19 us); it matters at short exposures. It is
applied as a shift of the measurement, `Ob::z = z_measured - d zdot`, with `zdot` the point's image velocity from the
frame's motion around its stamp (`PLSINT=1`: the samples integrated around the stamp, `rs.rs`), re-evaluated at the
current estimates before every solve and slide (`pls_refresh`). The smear lengths attenuate it for fast image motion.
Measured: +5 to +11 points of mean score with the fitted values ([exposure.md](reports/exposure.md) 14; tried.md item 4).

**Observation-time path of the general rig** (`timing.rs`; off unless a camera is `pose` or `full`). For camera c
the time of row y against the frame's stamp is

    tau = (stamp_c - stamp_frame) - offset_c + (y / H - 1/2) readout_c

and the body at `stamp + tau` comes from one motion table per frame (`rs.rs` `RsTab`: the samples integrated
backwards and forwards from the stamp over the union of the cameras' windows; rebuilt before every solve and
slide). `CAM<k>_TIME` chooses how the time enters: `stamp` (none); `shift` (the measurement shifted by the
displacement over tau, no columns: the row-time model above); `pose` (the residual at the moved pose, with exact
columns on pose, extrinsics and time states); `full` (`pose` plus columns on the frame's velocity: the RGB camera).
An observation whose tau is outside its camera's window (`CAM<k>_WIN`) is refused. `rs.rs` is only the motion table;
the rolling-shutter row term is in `timing.rs`.

**Camera-IMU time offsets.** Sign convention `t_true = stamp - offset`. Per camera `CAM<k>_OFFSET` (0 for the Aria
SLAM cameras) or the state `oc<k>` (letter `o`), readout `CAM<k>_READOUT` or `ro<k>` (`u`); on the IMU side `td`,
`ta` (section 6). None of them is a state in the default.

Where: `srif/core/src/pls.rs`: `setup`, `Win::pls_new`, `Brk::pls_refresh`, `pls_frsh`; `srif/core/src/rs.rs`:
`RsTab::build`; `srif/core/src/timing.rs`: `setup`, `Win::frame_tab`, `tm_join`, `obs_res_rs`, `rs_refresh`.
Switches: `PLS`, `PLSEPS`, `PLST0`, `PLSROW`, `PLSINT`, `PLSSMEAR`, `PLSSMEARP`, `PLSFE`, `PLSW`; `CAM<k>_TIME`,
`CAM<k>_OFFSET`, `CAM<k>_READOUT`, `CAM<k>_WIN`, `CAM<k>_STATES`.
More: [parasitic_light.md](reports/parasitic_light.md), [exposure.md](reports/exposure.md) sections 9, 14, 15, [general_rig.md](reports/general_rig.md).

## 11. The Earth's rotation

The world frame is fixed to the Earth (z along the plumb line). The gyroscope measures the rate against inertial
space, so each integration step uses `w_meas - bg - R' w_E` (R at the start of the step).

- **Vertical component** (P): `EARTHLAT=<deg>` turns the model on with `7.292115e-5 sin(lat)` about world z. The
  profile takes the latitude per recording from `srif/profiles/aria_latitude.txt` (`RP_LATTAB`, resolved by
  `run_profile.sh`; one default line for LaMAria recordings not listed).
- **Horizontal component** (off): `EARTHNORTH=<deg>` (true north in the world frame) adds `7.292115e-5 cos(lat)`
  along north; the filter does not know north by itself.
- **Coriolis** (off): `EARTHCOR=1` adds `-2 w_E x v`; `EARTHJAC=1` adds both terms' derivatives to the transition.

Applied in `nav::predict`, `nav::transition`, `calx::transition_cal` and the pre-integrator. Measured: -0.024 deg/min
of heading rate at night, nothing by day ([earth_rotation.md](reports/earth_rotation.md); tried.md item 5).

Where: `srif/core/src/nav.rs`: `Inertial::earth_*`, `earth_vec`, `earth_f`; `srif/core/src/io.rs` `earth_setup`.
Switches: `EARTHLAT`, `EARTHNORTH`, `EARTHV`, `EARTHH`, `EARTHCOR`, `EARTHJAC`, `EARTHSCALE`, `EARTHW`.
More: [earth_rotation.md](reports/earth_rotation.md).

## 12. The general rig and the RGB camera

**The rig**: up to `MAXCAM` = 8 cameras, described by configuration. A rig file (`RIG=<name>` for the copy of
`srif/core/rigs/<name>.rig` built into the binary (`rig.rs` `BUILTIN`; `RIGDIR=<dir>`: `<dir>/<name>.rig` from disk), or a path) is `KEY=value` lines copied into the environment unless already set, so any
key can be overridden per run. Without a rig file the rig is built from the plain switches (`PHCAMS`, `PHCAL`, `PLS*`,
`RGB*`, `CAL`) and computes the same numbers; the default uses none. Rig files: `aria` (the two SLAM cameras, `shift`
time), `aria_rgb`, `tumvi`, `sim_c4` (four simulated timed cameras). Per camera (`CAM<k>_*`): calibration
(`phcal:<line>`, a `K E S T` file, or `vrs:rgb`), image stream (`slam`, `vrs:rgb`, `png:<dir>`), the records of a
stream with its own stamps (`RECORDS`, `LEAD`, `STEP`, `TEMAX`, `BLURF`), shutter (global, rolling), readout, offset, time
mode and window (section 10), which parameters are states (`STATES`, letters `r t i o u`), and the front-end role
(`FE`: `slam` for the primary pair 0 and 1, `aux` for a camera that follows the pair's points and makes its own,
`none`).

**The RGB camera** (`RGB=1`; C off, P on where the recording has its `.vrs`): the Aria RGB camera (1408 x 1408 JPEG, 10 Hz, rolling
shutter, own stamps) as camera 2: an auxiliary camera of the front end (`RGBUSE` bit 1: SLAM points followed into it;
bit 2: points made on it) and a `full` camera of the estimator. The profile sets `RGBUSE=3 RGBTRY=100`, the offset
`RGBTD=-2.5` ms (the centre row is 2.5 ms after the stamp) and the readout `RGBRO=5` ms as constants, and its
extrinsics and focal length as states (`CAL` + `r2t2i2`; without them RGB hurts). **Exposure limit**: images exposed
longer than `RGBTEMAX` (10 ms) are not used; at night that is every image, and the camera stays configured without
observations. **Blur gates** (C off; P `RGBTEMAX=15 RGBBLURP=1.5 RGBBLURTE=10`, a limited use at night): `RGBBLURF=<px>`
drops at set-up, as `RGBTEMAX` does, an image whose predicted rotational smear (raw gyroscope rotation over the
exposure of the top, centre and bottom rows, times the focal length of the image as used) is longer. `RGBBLURP=<px>`
does not align a point in the RGB image of a frame when its predicted blur (the motion of its projection between the
body at its row time -/+ half the exposure, rotation and translation, at its current distance) is longer.
`RGBBLURLOG=<file>` writes one line per frame with an image that passed `RGBTEMAX`. Calibration and records come from the `.vrs` unless `RGBCAL`, `RGBCSV` are given (`srif_vrs::rgb`).
Measured: better on set 1 than without RGB, about +80 % time per frame ([rgb_camera.md](reports/rgb_camera.md) section 9).

Not general yet (`srif/core/README.md`, consistent with the refusals read in the code): more than two primary
cameras (stereo, cross-follow and re-acquisition are written for the pair); a time state in the `shift` form; the GPU
paths with more than three cameras or a moved-pose camera; lifted points with a moved-pose camera.

Where: `srif/core/src/rig.rs`: `apply_file`, `Rig::load`, `CamCfg`; `srif/core/src/timing.rs`: `setup`, `pre_setup`
(extrinsics of cameras 2+), `replay_model`; `srif/core/src/photo/mod.rs` `AuxO`; `srif/core/rigs/*.rig`;
`srif/profiles/aria.env`; `srif/vrs/src/rgb.rs`.
Switches: `RIG`, `RIG_NCAM`, `CAM<k>_*`, `RGB`, `RGBUSE`, `RGBTRY`, `RGBTEMAX`, `RGBBLURF`, `RGBBLURP`, `RGBBLURLOG`, `RGBTD`, `RGBRO`, `RGBCAL`, `RGBCSV`,
`RGBDIAG`.
More: [general_rig.md](reports/general_rig.md), [rgb_camera.md](reports/rgb_camera.md).

## 13. Matcher rigs: external correspondences

**What it is** (`MR=1`, needs `HIST=1`; off): the way to give the filter a correspondence it did not track itself
("this pixel of a frame 13 s ago and this pixel now are the same scene point"). Input: a match file
(`MRSRC=file:<path>`) with lines `Q <frame>` (query frames), `S <frame> <n>` (stereo matches of a query frame) and
`P <partner> <query> <cp> <cq> <n>` (matches between two query frames), in raw pixels. Nothing in the code is
specific to the matcher that wrote it.

- **Matcher rig**: a query frame is made a keyframe and, when it leaves, a historical keyrig marked as a matcher rig
  (at most `MRN` 8, not counted among `HISTN`); by default without its photometric points (`MRPHPTS`).
- **Partners** (at a query frame, `mr_deliver`): standing matcher rigs that the file pairs with it, within `MRRAD`
  (5 m), at least `MRGAPMIN` (8 s) older, mean optical axes within `MRANG` (60 deg); the `MRHISTN` (1) nearest in
  viewing direction.
- **Gates, in this order**, per camera pair of a partner: (1) per match, the query ray within `MRGATE` (3 px) of the
  segment the rig's ray maps to for distances 0.3 m to infinity (the filter's poses and extrinsics, `seg_err`); (2)
  the pair is used only with at least `MRMINH` (50) such inliers and a share `MRRATIO` (0.3) of its matches; (3) at
  most `MRMAXP` (150) inliers, taken round robin over a 6 x 4 grid of the query image by confidence.
- **Point from a pixel**: a key point of the rig without a point yet becomes a point hosted in the rig
  (`hist.rs` `hist_anchor_px`). With the file's stereo match within `MRSTGATE` (2 px) of its epipolar segment in the
  rig's other camera (`MRSTEREO=1`), from the pair (its relative inverse-distance sd must pass `HISTSIGR`); otherwise
  from one camera with an inverse-distance prior of relative sd `MRRHOSD` (1) around the two-view value of the match
  (or `RHO0`). Its bearing must pass `HISTSIGB`; its rows are on the point and the extrinsics columns.
- **Matcher observation**: the matching pixel in the query camera, weight `SIGPX / MRSIG` (0.9 px), one per point and
  camera per query, attached to the query frame; gated after the solve like any observation (no `HISTGATE`
  exemption, `add_frame`).

**Known gaps**: the matches are used at the query frame itself (zero delivery delay); the rig-side rows of a point
made from a rig's pixels have no intrinsics columns and no row-time shift (the query-side observations have both,
as every observation of a frame); matcher observations are logged as kind 1 (photometric). `MR` needs `HIST`, which
is refused with `GPU=1`, so matcher rigs cannot run on the GPU at all. Last measured (LoMa, return pairs only):
night +2.7 (inside the spread), day -2.5 / -4.9: a no go so far. What to try next, in order: [parked.md](parked.md) B2.

Where: `srif/core/src/mr.rs`: `Brk::mr_setup`, `mr_deliver`, `seg_err`, `Mr::is_query`, `mr_report`; `srif/core/src/hist.rs`
`hist_anchor_px`; `srif/core/src/slide.rs` (`slide`: a query frame is a keyframe; `elim_frame`: `take_pts`).
Switches: `MR`, `MRSRC`, `MRN`, `MRRAD`, `MRGAPMIN`, `MRANG`, `MRHISTN`, `MRGATE`, `MRMINH`, `MRRATIO`, `MRMAXP`,
`MRSIG`, `MRSTEREO`, `MRSTGATE`, `MRRHOSD`, `MRPHPTS`, `MRLOG`.
More: [low_light_execution.md](reports/low_light_execution.md), [low_light_plan.md](reports/low_light_plan.md), [parked.md](parked.md) B2.

## 14. Numerics and performance

**Factorizations.** All orthogonal transformations are Householder reflections, written to give the factors Eigen 3.4
gives (signs, pivoting order, rank decisions): `partial_qr`, `tri_qr`, the pivoted LDL' of the step, Cholesky, a
full-pivoting 3 x 3 LU with Eigen's condition estimate, the symmetric eigen-decomposition (`qr.rs`). Blocked forms in
`kern.rs`: matrix products (`matrixmultiply`), the lower triangle of `A B'`, the triangularization a panel at a time
(`qr_blocked`, `qr_blocked_par`) and rows added to a triangular factor (`qr_add_rows`, used by `ingest_rows`).

**The solve's structure** (`linearize.rs`). `layout`, once per solve, orders the active points by their "class" (the
set of frames that see them) and gathers the dense part of all point rows into one matrix CT. `reduce`, per point and
without allocation, eliminates the point on [markers of its prior rows | its local columns] and adds the local block
to a per-class accumulator that stays in cache. Three matrix products for all points then give the cross terms and
the dense-dense part; only the lower triangle of H is computed.

**Fixed-order parallelism.** Everything parallel (rayon, `OMP_NUM_THREADS`, S 4) is split into fixed chunks that
depend on the sizes only and summed in a fixed order: results do not depend on the number of threads (`regress.sh`
checks 1 thread against n, trajectory and observation log identical).

**Vector instructions** (AVX2, FMA, found at run time): the matrix products; `mat::dot` on 32 entries or more; the
observation model on four observations of a point at a time (`obs4.rs`); the patch samples of the front end (same
bits as the scalar form). `SIMD=0`: the scalar forms; `ROWCHUNKS=0`: one factorization of a stack of new rows.

**Single precision** (feature `f32`; parked): `Real` becomes f32; time stamps, parsing, the random generator, the
camera models of `srif-models`, the total cost and the dense step's factorization stay in double; thresholds that
assume the precision are `prec!(double, single)`. Pure CPU f32 loses accuracy ([parked.md](parked.md) A).

**GPU** (feature `cuda`, `GPU=1`; parked): the front end, the solve and the elimination passes on the device, point
rows resident there (`GPURES=1`), normal equations accumulated in double in single precision (`GPUMIX=1`); this
description follows `srif/gpu/README.md` and the heads of the GPU files. The default cannot use it: with `GPU=1`,
`HIST=1` is refused (`hist.rs` `hist_setup`), and so are the row-time model (`pls.rs` `setup`) and moved-pose cameras
(`timing.rs` `setup`); with intrinsics or IMU states (or lifted points, `MATMARG`, a pinhole camera) the GPU solve is
skipped and the CPU solve runs (`gsolve.rs` `gpu_solve_eligible`).

**Time per frame.** The final log line "time per frame (ms)" gives mean, median, 95th percentile and maximum for the
solve and the slide; `PROF=1` adds every stage, `FRAMETIMES=<file>` one line per frame. On the clips of
[reacquisition.md](reports/reacquisition.md) (item 5) the default without and with historical keyrigs took 52.2 and 63.5 ms per frame.

Where: `srif/core/src/qr.rs`, `kern.rs`, `mat.rs` (`dot`, `simd`), `obs4.rs`, `linearize.rs`, `elim.rs`
(`ingest_rows`), `prof.rs`, `lib.rs` (`Real`, `prec!`, `tol`); GPU: `gpu.rs`, `gsolve.rs`, `gslide.rs`, `dstore.rs`,
`photo/fe_gpu.rs`, kernels in `srif/gpu/cuda`.
Switches: `OMP_NUM_THREADS`, `SIMD`, `ROWCHUNKS`, `ELIMSEQ`, `ELIMSTEPS`, `ELIMCHK`, `PROF`, `FRAMETIMES`, `GPU`,
`GPUSTAGES`, `GPURES`, `GPUMIX`.
More: `srif/core/README.md` ("How the work is done", "Single precision"); `srif/gpu/README.md`.

## 15. Verification tools

- **Simulation** (`srif sim <seed> <T> <N> <L> [near|mid|far]`, `sim.rs`): simulated trajectory, IMU and points, drawn
  with the random numbers of the original C++ (`rng.rs`). Prints rmse of position, attitude, velocity, NEES of
  position and attitude (3 if consistent), scale and yaw errors with their chi2, and the false scale information of
  the linearized rows. Calibration errors (`SIMROT`, `SIMGM`, `SIMAM`, `SIMK<k>`, `SIMSTEREO`) and timed multi-camera
  rigs (`SIMNCAM`, `SIMCAM<k>_*`) can be simulated.
- **Turns in place** (`srif spin <seed> <frames> <points>`, `histsim.rs`): a head-worn rig that stands, walks and
  turns about the vertical with a gyroscope scale error (schedule `SPIN`), for the historical keyrigs.
- **Self-test** (`srif selftest`, `selftest.rs`): the elimination of a dense scalar against dense algebra for every
  `POL`, with all points coupled and with one.
- **Unit tests** (`cargo test --lib`; about forty, in `qr.rs`, `kern.rs`, `nav.rs`, `obs4.rs`, `linearize.rs`,
  `calx.rs`, `pls.rs`, `rs.rs`, `timing.rs`, `hist.rs`, `rig.rs`, `photo/align.rs`, `pre/factor.rs` and others):
  Jacobians against central differences, vector paths against scalar ones, the cross-blurred alignment, rig tokens.
- **Run-time checks**: `CHK=1` (Jacobians against finite differences in a run), `ELIMCHK=1` (both elimination paths
  compared), `GAUGE=1`, `GPUCHK=1`.
- **Regression suite** (`srif/regress.sh [quick|full]`): unit tests of every crate in both precisions, `selftest`,
  300-frame runs of LaMAria R_01_easy against stored references `srif/regress/*.ref` (the last 50 trajectory lines
  without the time column, and the final log lines without times), simulations (`sim1`, `sim2`, `simcal1`,
  `simlift*`, `*_f32`), thread-count independence, GPU against CPU where a GPU is present. Exact by default;
  `ROUNDING=1` accepts rounding differences on another machine; `REGEN=1` rewrites the references. Most of its runs
  use run.sh's settings **without** the start alignment and without the Aria profile (`ref`) and variations of them
  (`nolat7`, `fej0`, `lift*`, `onecam`, `cal`, `calfg`, `fixed`: the estimator on `ref`'s observation log with
  `PHOTO=0`; full mode adds TUM-VI `room1`). Four runs go through `srif/run.sh` itself: `default`
  (R_01_easy with the earlier Aria profile `aria_v2`, pinned so that its reference stays valid: start alignment, calibration
  start, row time, Earth's rotation, keyrigs), `default_v3` (the same with `aria_v3`, the default of baseline n.5),
  `default_aria` (R_01_easy with the current Aria profile `aria`, named explicitly, without label maps) and
  `default_room1` (TUM-VI room1). Without the recordings R_01_easy and room1 the runs on them
  are skipped and the suite ends with `REGRESS INCOMPLETE`. The tracks of all these runs are stored in
  `srif/regress/tracks/` (the first 300 frames of the files the references were recorded with).

Where: `srif/core/src/sim.rs`, `histsim.rs`, `selftest.rs`, `rng.rs`; `srif/regress.sh`, `srif/regress/`;
`srif/core/examples/` (`simdump`, `kernbench`, `fe_prims`: comparison aids).
More: [one_crate.md](reports/one_crate.md) (how this crate was checked bit for bit against the binaries it replaces).

## 16. Other things a newcomer needs

| topic | what to know | where |
|---|---|---|
| Running | `srif/run.sh <tag> <seq> [ENV=val ...]`: estimator and evaluation on a tracks file made by `srif/tracks.sh`; outputs `<work>/out/<seq>_<tag>.{txt,log,sum,rpe,obs}`. A LaMAria recording is one with a folder `<data>/lamaria/<seq>/raw`, anything else a TUM-VI sequence. Later `ENV=val` override everything (`BIN=`, `MAXF=`, `PROFILE=`). Data root, work root, binaries: `srif/tools/paths.sh` and [srif/README.md](../README.md) "Settings"; download and evaluation helpers `get_tumvi.sh`, `get_lamaria.sh`, `eval_tumvi.sh`, `eval_lamaria.sh` | `srif/run.sh`, `srif/README.md` |
| Profiles | `KEY=value` lines added after run.sh's settings; `RP_*` keys resolved per recording (`RP_LAMARIA_ONLY`, `RP_NEEDS_EXPO`, `RP_NEEDS_VRS`, `RP_VRS_CAL`, `RP_NEEDS_SEM`, `RP_LATTAB`, `RP_CALMEANDIR`); `aria` (default on LaMAria), `aria_v3` (the default of n.5), `aria_v2`, `aria_v1` (earlier Aria profiles), `aria_rgb` (`aria_v2` + the RGB camera), `tumvi` (empty); `PROFILE=none`; label maps from `SRIF_SEM`, `SRIF_SEMDELAY`, `SRIF_SEMLIVE` | `srif/run_profile.sh`, `srif/profiles/` |
| Batch, score | `batch.sh <jobs file>` runs run.sh lines in parallel; `score.sh <tag>` computes LaMAria's official score with the benchmark's code | `srif/batch.sh`, `srif/score.sh` |
| Building | `TARGET=vrs srif/build.sh build --release -p srif -p srif-track -p srif-vrs -p srif-eval --features srif/vrs,srif-track/vrs`: the binaries the run scripts take (`srif/target/vrs/release/`); cargo inside the memory guard (`srif/tools/memguard.sh`), `TARGET=<name>` per builder (default `target/main`); features `vrs`, `f32`, `cuda`. run.sh also caps virtual memory (`MEMCAP`, 6000 MB, 12000 with the SIFT tracker inside; a cap, a run uses about 2 GB) | `srif/build.sh`, `srif/core/Cargo.toml` |
| Tracks file | from `srif-track` (via `srif/tracks.sh`): header `S` focal, `E`/`E1` extrinsics, `C` cameras, `I` initial state, `N` noise densities; per frame `F t ni no`, segments `dt w a`, corners `id cam x y` (normalized) | `srif/track/README.md`, `srif/core/src/io.rs` |
| Command line | `srif real <tracks> <obs log or -> <out>`, `srif sim`, `srif spin`, `srif dump <tracks> <obs> <out tracks>`, `srif selftest` | `srif/core/src/main.rs` |
| Replay | an observation log replaces the front end (`srif real <tracks> <log> <out>` with `PHOTO=0`); `KINDS` selects corners, photometric, found again | `srif/core/src/io.rs` |
| Logs | stderr: a line every 200 frames; at the end the counters (observations given, linearized, gated, lost), elimination statistics, latents kept, calibration states with sigmas, keyrig and timing statistics, time per frame | `main.rs`, `stats.rs`, `calx.rs` `report`, `hist.rs` `hist_report` |
| Evaluation | `srif-eval ate` (ATE), `srif-eval rpe` (error per time window; `--interp --snap` for sparse ground truth) | `srif/eval/src/main.rs` |
| `.vrs` images | Meta's VRS library through a C shim, the same pixels as the PNG folders; `srif-vrs rgb-side` writes the RGB side files | `srif/vrs/README.md` |
| Diagnostics | `STATELOG`, `CALXCOV`, `RESCORR`, `PLSLOG`, `HISTLOG`, `MRLOG`, `DBGIT`, `STDIAG`, `VIADBG`, `LIFTDBG`, `GATEORACLE`, `ONECAM` (camera 0 only): off by default | the module that reads each |

## 17. Module map

Every source file of `srif/core/src` (paths relative to it), and one line per sibling crate.

| file | role | section |
|---|---|---|
| `main.rs` | modes, the loop over the frames, restarts of the start and after a divergence, final log lines | 1, 7 |
| `restart.rs` | what crosses a restart: the trajectory file and held lines, segments, splice, late-start warning | 7 |
| `lib.rs` | `Real` (f64 or f32), `prec!`, `tol`, the module list | 14 |
| `config.rs` | the solver's switches in one struct (`Config::from_env`) | 2-4 |
| `brk.rs` | `Brk`: window, points, dense block, start state, scratch buffers | 1 |
| `points.rs` | `Ob`, `Fr`, `Pt`, `Data`, `Win`; observation model, inertial residuals, dense deviation | 1, 2, 4, 5 |
| `cam.rs` | the ideal camera (whitened coordinates) and the real camera model of the loader (`Kb`) | 2 |
| `nav.rs` | navigation state, inertial prediction and transition, rotations, the Earth's rotation | 5, 11 |
| `io.rs` | tracks file, observation log, first-frame prior, Earth setup, trajectory lines, `dump` | 1, 3, 16 |
| `optimize.rs` | `add_frame` (prediction, observations, new points, gate), `solve`, `init_depth` | 2 |
| `gatelog.rs` | log of the newest-frame gate (`GATELOG`) | 4 |
| `linearize.rs` | cost and normal equations: `layout`, `reduce`, the three products | 2, 14 |
| `obs4.rs` | the observation model on four observations at a time | 14 |
| `slide.rs` | the slide: classification, observations to rows, re-hosting, frame elimination | 3, 4 |
| `elim.rs` | dense block: new columns, new rows, elimination of dense scalars (`POL`) | 3 |
| `latents.rs` | latents: frames to latents, whitening, selection, compression | 3 |
| `gauge.rs` | gauge diagnostics (`GAUGE`); the direction `FEJ=3` projects out | 3 |
| `lift.rs` | lifted points (parked) | 4 |
| `cal.rs` | extrinsics states, priors, the calibration walk, `CALSET`, `CALFEM` | 6 |
| `calx.rs` | intrinsics, IMU matrices, time offsets as states; safe start; raw samples; report | 5, 6 |
| `start.rs` | start alignment, start rules, fallback, start-at-rest fix, `START`, diagnostics | 7 |
| `photo/mod.rs` | front end: options, state, the four hooks, sky filter, observation log | 8 |
| `photo/track.rs` | per-frame tracking, stereo search, new points, re-acquisition, realignment | 8, 9 |
| `photo/align.rs` | templates, alignment, cross-blurred alignment, 2 x 2 eigen-decomposition | 8 |
| `photo/img.rs` | images: PNG, `.vrs`, JPEG of the RGB stream, pyramid | 8, 12 |
| `photo/cand.rs` | candidate pixels for new points | 8 |
| `photo/lplog.rs` | alignment log (`LPALOG`) | 8 |
| `photo/sem.rs` | semantic masks (`SEMMASK`): file, matching, points dropped; far-only sky (`SEMSKYRHO`), its inside split off (`SEMSKYIN`); delayed maps (`SEMDELAY`); no action while the filter starts (`SEMSTART`); live maps (`SEMLIVE`: requests, records applied); short tracks (`SEMSHORT`) | 8 |
| `photo/sem_live.rs` | (`SEMLIVE`) the label-map server's child process, its worker thread, the protocol, the map frames | 8 |
| `photo/fe_gpu.rs` | the front end on the GPU (feature `cuda`) | 14 |
| `hist.rs` | historical keyrigs: keep, anchor, adopt, thin; points from a rig's pixels | 9, 13 |
| `histsim.rs` | simulation of turns in place (`spin`) | 15 |
| `mr.rs` | matcher rigs and matcher observations (`MR`) | 13 |
| `pls.rs` | parasitic-light row time of the SLAM cameras | 10 |
| `rs.rs` | motion table of the body around a frame's stamp | 10 |
| `timing.rs` | observation-time path of every camera (`stamp`, `shift`, `pose`, `full`), streams and records | 10, 12 |
| `rig.rs` | rig files, `CAM<k>_*` keys, `MAXCAM` | 12 |
| `qr.rs` | Householder triangularizations, LDL', Cholesky, 3 x 3 LU, eigen-decomposition | 14 |
| `kern.rs` | dense kernels: products, blocked triangularizations, rows added to a factor | 14 |
| `mat.rs` | matrix types, block helpers, `dot`, `simd` | 14 |
| `prof.rs` | stage timing, per-frame times | 14 |
| `stats.rs` | counters of a run | 16 |
| `fmt.rs` | number formatting as the C++ streams print it | 16 |
| `sim.rs` | simulation (`sim` mode) | 15 |
| `rng.rs` | the C++ standard library's random generators | 15 |
| `selftest.rs` | `selftest`: elimination against dense algebra | 15 |
| `gpu.rs` | the GPU switch (`GPU`, `GPUSTAGES`) | 14 |
| `gsolve.rs` | the solve on the GPU | 14 |
| `gslide.rs` | the elimination passes on the GPU | 14 |
| `dstore.rs` | point rows resident on the device (`GPURES`) | 14 |
| `pre/mod.rs`, `pre/defs.rs` | the vendored RC pre-integrator: module list, types (changes in `pre/CHANGES.md`) | 5 |
| `pre/factor.rs` | the pre-integrator as the frame-to-frame inertial factor (`PREINT`) | 5 |
| `pre/imu_types/*.rs` | its IMU measurement, noise and calibration types | 5 |
| `pre/lie/*.rs` | its SO(3) | 5 |
| `pre/preintegration/*.rs` | its pre-integration, motion integral, compensation Jacobians | 5 |

Outside `src`: `srif/core/rigs/*.rig` (section 12), `srif/core/examples/` (section 15), `srif/core/build.rs` (library
path of the CUDA toolkit).

| sibling crate | role | section |
|---|---|---|
| `srif/models` | camera models with intrinsics Jacobians, VI-BA's IMU model and priors, a second-IMU model (unused) | 6 |
| `srif/track` | `srif-track`: the corner tracker; writes the tracks file | 1, 16 |
| `srif/eval` | `srif-eval`: ATE and windowed error of a trajectory | 16 |
| `srif/gpu` | CUDA kernels of the tracker, the front end and the estimator (parked) | 14 |
| `srif/vrs` | `srif-vrs`: Aria `.vrs` images through Meta's VRS library; RGB side files | 8, 12, 16 |
