# Parked items: things to take up again later

Kept current by hand. Each entry: what it is, where it stands, why it is parked, and what should be true before it is
worth another look. Switches are environment variables of the Rust estimator (`srif/`).

**Where things are.** This is the living copy (`srif/docs/parked.md`; until 2026-11-27 it was `report/parked.md` of
the experiment directory). A linked report is a dated copy in [reports/](reports/README.md). Paths starting with
`tools/`, `out/`, `build/` or `data/` are in the experiment directory `experiments/msckf_curvature_cpp/causal/
sliding_marg/real` of the repository (scripts, outputs and frozen binaries of the studies), not in the release folder
`srif/`; `srif/...` paths are from the repository root; the copies `srif/core_*` are in git under the tag
`srif-copies-2026-11-27`.

Brought up to date on 2026-11-27 against the later reports (each changed entry says what changed). The log of every
line of work, with its numbers and where the code is, is [tried.md](tried.md). The default since 2026-11-26 is plain
`srif/run.sh` (`build/srif_u6`, `srif/profiles/aria.env`, `VIARULE=2`); before it, `PROFILE=aria_v1 VIARULE=1` with
`build/srif_u5`.

## A. Parked by decision

| item | state | why parked | take up again when |
|---|---|---|---|
| **Thermal laws as the mean of the calibration states** (`CALMEAN` table, `CALMEANHOLD`; the states themselves are no longer parked) | changed: the calibration states (focal lengths, gyro matrix; hold until the gyro bias settles, gradual opening) are in the default since 2026-11-25 without a thermal table (`srif/profiles/aria.env`; [consolidation.md](reports/consolidation.md) section 4); the table is a switch of `srif/core`, off (`RP_CALMEANDIR` in a profile). Measured in [calibration_thermal.md](reports/calibration_thermal.md) (branch `thermal-cal-states`; copy `srif/core_cal` removed 2026-11-24): turn test 0.505 -> 0.198 deg without the table, equivalent with it within the run-to-run spread; the losses then were sequence_1_20 and 4_10; with today's default 1_20 scores 66.1 / 68.4 ([set1_scores_v2.md](reports/set1_scores_v2.md)) and 4_10 81.1 / 89.0 ([low_light.md](reports/low_light.md)) | the table adds nothing once the states are on ([consolidation.md](reports/consolidation.md) 4: equivalent within the rounding spread on the turn test and four recordings); the tables exist for the training recordings only | the states need a better starting point or a cold-start case shows the table matters |
| **Parasitic light sensitivity of the SLAM cameras** (row- and exposure-dependent image time, up to ~3 ms at the bottom rows in bright daylight) | changed: no longer parked. Built ([parasitic_light.md](reports/parasitic_light.md), 2026-11-24), merged into `srif/core` (`PLS*`, [consolidation.md](reports/consolidation.md)), in the default profile since 2026-11-25, with the fitted values (gap 0.35 ms, sensitivity 1/89, photometric smear 0.8 px; [exposure.md](reports/exposure.md) 14.7) since 2026-11-26. What is still open: eps and t0 as states (barely observable, [parasitic_light.md](reports/parasitic_light.md) 8), the smear length of the corner tracks (assumed 5 px, never measured, [exposure.md](reports/exposure.md) 14.1), a simpler low-brightness form (section B) | | |
| **Lifted points** (13-vector in the host frame, exact-linear inertial rows) | functional, under regression tests in `srif/core` (`LIFT`, `LROW`, `LBACK`); helps only one-camera LaMAria with our own front end, worse on TUM-VI outdoors, 2.3x time; no working hybrid with first-estimate Jacobians | no gain on the benchmark | data sets with little excitation; also the open design for lifted points carrying camera-position / calibration columns |
| **Single precision** (f32 on CPU and GPU) | builds and runs; GPU mixed precision 8.4 ms/frame, accuracy close to f64; pure CPU f32 poor (R_04 1.49 %) | user: roughly functional is enough for now | a speed / embedded work stream; where exactly precision is lost was not studied |
| **Health check with restart at start-up** (`RESTART`, `HC*`) | implemented in `srif/core_init` (removed from the tree 2026-11-24, commit 93273ed; in git history), left out of the merge; 7 restarts, 1 start saved, 1 good start lost; the speed-based restart `VIASN` of start rule 2 ([startup.md](reports/startup.md) 11) is in `srif/core`, off | not better than the alignment with grace time | if runaway starts reappear on new data |
| **Indoor/outdoor transitions, doors** | measured ([exposure.md](reports/exposure.md) section 10, test set [expo/transitions.txt](reports/expo/transitions.txt)): points are lost, accuracy is not | no accuracy to gain on these recordings (7 doors on 2 recordings) | recordings with many doors, or if set 3 shows errors concentrated there |
| **Exposure / gain metadata in the front end** (`EXGAIN`, `EXSAT`, `EXZ`, uniform exposure-dependent time) | all measured neutral or worse ([exposure.md](reports/exposure.md) section 4) | rejected, not just parked; only the exposure data files and the exposure-based start time are kept | a per-row brightness model from the parasitic-light work could make a metadata gain consistent |
| **Re-acquisition of lost points beyond what the keyrigs find** (re-hosting of the kept points of keyframes that are not adopted, `HISTREHOST`; identification of a keyrig point with a newly made point at its place, `HISTID`; a descriptor search for kept points; a deeper keyrig memory, `HISTFAR` / `HISTN`) | `HISTREHOST` and `HISTID` are built, off by default; the descriptor search was measured offline only and not built; the deeper memory is a matter of settings | more finds after short gaps did not change the accuracy; the identification proposes mostly neighbours that look alike, which the consensus refuses; on points lost for good a descriptor found no more than the aligner; only a small part of the lost points is kept at all | if the deeper keyrig memory proves useful: which points are kept, the cost per frame, and an identification test in 3D that uses the uncertainty of the two points |

## B. Worth a second look once other things are better

| item | what we know | what a second look would do |
|---|---|---|
| **Principal point and distortion as states** (`CALINT=fc`, `CALINT=all`; implemented with Jacobians, VI-BA models) | only focal length was studied behind the safe start procedure; the thermal fits found no law for the principal point; VI-BA on XB1 showed a principal-point / extrinsics trade-off; the principal-point probes planned in the set 3 diagnosis (3_8, 3_12) were not run (stopped 2026-11-26) | run them behind the hold + gradual opening, on the turn test and full length; needs the uncertainty item below to be credible |
| **Accelerometer matrix, gyro g-sensitivity, IMU axis misalignment** (`am`, `gm`; full VI-BA IMU model in `srif/models`) | `gm` alone absorbs focal-length error; accelerometer scale showed no thermal law; `am` not evaluated alone. Added since: `gm` is in the default; without it no significant change on the test recordings of set 1 and the set 3 subset (training: set 1 81.9 against 81.3, set 3 87.0 against 85.4), reduced to its scales = the default ([set1_scores_v2.md](reports/set1_scores_v2.md), [set3_scores_v2.md](reports/set3_scores_v2.md)); the further fields `gs g2 ao gn an` exist with `PREINT=1` ([preintegration.md](reports/preintegration.md) 8; `ao` with `gm` refused: its `gm` columns are wrong) | evaluate once focal length is settled, so the states do not absorb each other's errors |
| **Camera-IMU time offset** (`td`, `ta`) | states exist; in daylight the offset estimate and the heading disagreed by ~1 ms in sign ([yaw_drift.md](reports/yaw_drift.md) 5.2). Changed by [exposure.md](reports/exposure.md) 15: the +0.4-0.75 ms camera-gyro offset at long exposure was an artefact of the offline scripts (with the trapezoid -0.15 .. +0.24 ms, the filter's `td` 0.00-0.03 ms); the corrected accelerometer offsets as pinned `ta` add nothing (turn test, rate test, full length) and are not in the default. Whether the daylight `td` disagreement remains with the parasitic-light model on: not re-measured | a batch adjuster (VI-BA) is where the accelerometer offsets matter ([exposure.md](reports/exposure.md) 15.4) |
| **Filter over-confidence** (correlated residuals) | released states move 2.4-4.8 prior sigmas in one frame, so priors do not bind; correlated residuals measured earlier (`RESCORR`). Since: per-observation 2 x 2 information weights of the photometric alignments (`PHWINFO`, [low_light_execution.md](reports/low_light_execution.md) W0 / W1): the alignment's gradient matrix predicts the night residuals, but weights built on it lose 2.8 points uncapped and equal the default capped (no go; not ported) | a noise model that makes the stated uncertainty credible; prerequisite for any tightly-priored calibration state |
| **Second IMU** (imu-left) | modelled (multi-IMU as in VI-BA), never used; both IMUs are read by the converter | add it as a second inertial factor; the two gyros have different thermal behaviour, which may also expose the steady heading rate |
| **Steady heading rate** (full length with the calibration states: -0.12 to -0.17 deg/min on the sunlit recordings sequence_2_11, 3_17, 3_18 of glasses A, +0.17 at night on sequence_4_11, ~0 on glasses B) | changed: the rate test was built and run ([steady_rate.md](reports/steady_rate.md), `tools/ratetest.sh`, 43 clips). The sunlit negative part is the row skew of the images at short exposure, removed by the parasitic-light model now in the default ([parasitic_light.md](reports/parasitic_light.md)); the Earth's rotation is not the rate ([earth_rotation.md](reports/earth_rotation.md): -0.004 day, -0.024 night); the night rate of the old default (+0.14 / +0.17 on 4_10 / 4_11) is gone with the keyrigs of today's default (-0.01 / +0.00, [low_light.md](reports/low_light.md) 5.2). Left: a positive baseline, the same in every class once the row delay is removed, cause not determined ([steady_rate.md](reports/steady_rate.md) 1.6, [earth_rotation.md](reports/earth_rotation.md) 1.7); the set 3 diagnosis (last touched there, parked 2026-11-26) lists as not determined the remaining +0.02 to +0.04 deg/min of glasses A with the gyro matrix and the counter-clockwise rate of warm glasses-B recordings (+0.093 above 25 C, +0.015 at or below). Not settled | the baseline: what it is (image side or estimator, per [earth_rotation.md](reports/earth_rotation.md) 7) |
| **Night front end** (sequence_4_11) | 20-37 % of alignments fail the correlation test against 2-3 % in daylight, rising with motion blur; lowering the threshold made it worse. Changed by the low-light work ([low_light.md](reports/low_light.md), [low_light_research.md](reports/low_light_research.md), [low_light_execution.md](reports/low_light_execution.md)): keeping more short tracks did not help (median filter -9 points, noise-aware threshold diverged, 7 x 7 patches neutral on 300 s); blur weights did not separate from the spread; the cross-blurred alignment (`PHXBLUR=1`) is the one positive result (night +3.4 on four runs, at the size of the spread; day +1.7 / +0.2), ported as a switch, off. Its default is not decided ([CONSOLIDATION.md](reports/CONSOLIDATION.md) 6, item 3) | the cross-blur set runs of [CONSOLIDATION.md](reports/CONSOLIDATION.md) 6; then the items of [tried.md](tried.md) "not tried" (alignment on pyramid level 1, B3) |
| **Start alignment details** | biases are not estimated in the alignment; two stairs starts do not determine the scale in 1-1.5 s (cause not examined); about 1 s of one thread per attempt; `VIAFIT=5` tuned on one start. Since: start rules 1 and 2 ([startup.md](reports/startup.md) 10, 11; rule 2 in the default since 2026-11-26, its 3 m/s bound chosen on one case); safety net `VIASN` off; the night start at rest of sequence_4_2 fixed by holding the photometric front end until motion (`RESTPH=1`, [lowlight/nightfix_study/nt_status.txt](reports/lowlight/nightfix_study/nt_status.txt)), ported as a switch, off, to be checked on other starts ([CONSOLIDATION.md](reports/CONSOLIDATION.md) 5) | only if starts become a problem again or the 1 s delay matters |
| **Exposure-based start for starts at rest** (`tools/expo_t0.py`) | R_07 first window 1.87 -> 0.22 deg with it; the alignment alone covers sequence_2_11; checked on two recordings | a rule inside the estimator's grace window if more recordings show it |
| **Iterations per solve on TUM-VI outdoors** | the cap of one iteration costs ~14 % there (2.62 vs 2.30 m), nothing on LaMAria | iterate only when the step is large |
| **Extrinsics drift prior from the frame deformation model** (`the `glasses_fem` study`, toe mode) | the walk-only form gave no gain | again with credible uncertainty and with focal length settled |
| **Thermometer-free thermal mean** (the filter's own gyro bias as thermometer, good to 0.65 K / 1.2 K) | emulated from stored runs, not implemented in one pass | only if the thermal mean becomes useful |
| **Track recovery / longer tracks** (historical point-holding frames, sphere-cell re-acquisition; user's designs) | changed: `HIST=1 HISTGATE=20` is in the default since 2026-11-26 (`srif/profiles/aria.env`; merged into `srif/core`, [merge_three.md](reports/merge_three.md)), as part of the candidate default that improved the results on set 1 and on the set 3 subset clearly (with the fitted row-time values and start rule 2; the keyrigs' own share of that was not separated on the sets). `REACQ=2` and `HISTGAPMIN=30` were never run on the full sets; `REACQ=2` at night: sequence_4_11 70.3 / 70.9 against the default's 79.8 / 83.0, 4_10 88.6 (one sample) against 81.1 / 89.0 ([low_light_research.md](reports/low_light_research.md) 2.2). The text below is the entry of 2026-11-25: **DONE as an experiment 2026-11-25** (`srif/core_hist`, switch `HIST`; report [reacquisition.md](reports/reacquisition.md); status `out/jobs/hk_status.txt`). Historical keyrigs (6 dense columns each, one per 45 deg cell of viewing direction, at most 8) hold the lost points; a point found again is observed from the keyrig that saw it. Turn test 0.184 -> 0.085 / 0.070 deg, scores of the four training recordings run up by 2-21 points (set 3: 71.7 -> 82.4 / 82.9, 60.7 -> 82.0 / 85.8); +22 % time. The existing `REACQ=2` (kept points re-hosted, off by default, never run on the turn test before) gives the same gains at about the same cost (+15 % on short clips, more at full length): the user's claim that re-hosting miscalibrates the scale is not confirmed. `HISTGAPMIN=30` (re-acquisition only after 3 s) keeps the turn-test gain and removes one disturbed rate-test clip, and is 3 points lower at full length on two recordings (inside the rounding scatter of these runs, up to 3.8 points). **Open**: the full sets for `HIST=1 HISTGATE=20` (with `HISTGAPMIN` 0 and 30) against `REACQ=2` against the default; why the pull on the heading change per turn is the same on recordings where the default has no error per turn; the shift of the sunlit rate (-0.13 deg/min, every form of re-acquisition, unexplained); a keyframe on entering an empty direction cell (not needed so far); corner tracks have no template; returns after minutes (`HISTAGE`, wider search). By-product: the spread of the gyroscope scale between recordings is a thermal law (-0.20e-3 / K glasses B, +0.17 glasses A; 0.3-0.4e-3 left) | SLAM Dunk's long tracks come from its SIFT stage |
| **Magnetometer, barometer** (the RGB camera is no longer parked) | changed: the RGB camera is read and used (`srif/core_rgb`, [rgb_camera.md](reports/rgb_camera.md); recommended `RGB=1 RGBUSE=3 RGBTRY=100 RGBTEMAX=10`: better on set 1 than without, +80 % time per frame; ported into the consolidated crate as a switch, off, with a profile `aria_rgb.env`, [CONSOLIDATION.md](reports/CONSOLIDATION.md)). The magnetometer was read offline once for north ([earth_rotation.md](reports/earth_rotation.md) 1.9, 8), not in the filter; the barometer is not read | magnetometer as a heading reference is the cheapest test |
| **Set 3 diagnosis: which calibration states to estimate, per recording** (user, 2026-11-26: stopped and parked) | a draft study: what remains against the old focal configuration is the heading rate only (+0.10 deg/min counter-clockwise in the default); short-exposure row time over-corrected by the old values; without the gyro matrix no significant change; sequence_3_8's uniform +0.13 deg/min, warm glasses B +0.093 vs cold +0.015 deg/min (cause not established); stopped before the full VI-BA calibration model / principal-point probes on 3_8 and 3_12 | resume when the filter has Schmidt (consider) states and can switch the calibration of specific parameters on and off online: that may be exactly the fix (calibrate what the recording can determine, consider the rest) |
| **Simplified parasitic-light model for low brightness** (user, 2026-11-26) | the fitted row-time model (`PLS*`, default since 2026-11-26) evaluates a per-observation time; at long exposures the effect is small and nearly uniform. Added from [low_light.md](reports/low_light.md) 5.6: at night the model applies 0.045 ms and 0.007 px in the mean (0.026 ms, 0.004 px with the fitted values), and `PLS=0` was neutral within the rounding spread on sequence_4_11 and 4_3 (old default). The global-shear form itself was not built; not settled | look into later: a single global shear per frame (or none) in the low-brightness case, judged against the full model on night and dim recordings and on cost |
| **Simpler re-acquisition, fewer keyrigs** (user, 2026-11-26) | historical keyrigs (`HIST=1`, default since 2026-11-26) grow the dense block from 83 to ~146 columns (+22 % time side by side); `REACQ=2` alone gave the same gains on the turn test and two recordings ([reacquisition.md](reports/reacquisition.md)). Added since: `REACQ=2` in place of the keyrigs at night lost on sequence_4_11 (70.3 / 70.9 against 79.8 / 83.0) and was within the spread on 4_10 (88.6, one sample, against 81.1 / 89.0; [low_light_research.md](reports/low_light_research.md) 2.2); keyrigs from smeared night frames re-acquire about as much as sharp ones and are thinned within ~7 frames ([low_light_execution.md](reports/low_light_execution.md) B1(b)). Not settled | look into later: fewer keyrigs (smaller `HISTN`, coarser yaw cells, keyrigs only after the 3 s gap that carries the gain) or the REACQ path alone, against the full sets |
| **Magnitude of gravity from latitude and elevation** (user, 2026-11-29) | one constant today (`GRAVITY=9.806` for LaMAria in `srif/run.sh`, 9.81 built in); normal gravity at the site's latitude and elevation is about 9.807 (formula, not checked against a published value); a 4 mm/s2 error showed as a shift of the accelerometer bias along gravity | the value from the latitude table plus one elevation per recording (GPS, or a constant for the site); turn test and full length against 9.806 |
| **Direction of gravity along the trajectory** (user, 2026-11-29) | gravity is one fixed direction in the world frame; the plumb line turns by distance / Earth radius: 0.027 deg at 3 km from the start (4.6 mm/s2 of horizontal acceleration if mismodelled; as a rate at walking speed 0.045 deg/h, 330 times below the Earth's rotation of [earth_rotation.md](reports/earth_rotation.md); height of a level path against the start's tangent plane 0.71 m). Expected, not measured: the filter's tilt follows the local plumb line, so its trajectory is in a local-level frame, as map coordinates are; the effect should be larger where distant places are tied under one gravity direction (batch adjustment, smoothing, loop ties) and in the bias states | the horizontal extent of every recording; the simulator with a long straight walk and a turning plumb line; if it shows, a position-dependent gravity direction next to the Earth-rotation terms (`srif/core/src/nav.rs`) |
| **Moving-platform recordings** | left out of all tests | when the rest works on the other challenges |

## B2. To revisit after the consolidation: matcher rigs (external correspondences in the filter)

User, 2026-11-27: the code is ported into the consolidated crate (switch `MR`, off by default; [CONSOLIDATION.md](reports/CONSOLIDATION.md)
section 7) and is to be revisited after the consolidation. Full report: [low_light_execution.md](reports/low_light_execution.md) (sections
"Step 1.0" and "Reduced oracle"), plan [low_light_plan.md](reports/low_light_plan.md), scripts `lowlight/execution_study/lp_mr*.py`,
`lp_loma.sh`, match files `out/jobs/lp_mr/<seq>.mr`, binary `out/jobs/lp_bin/m6`.

**What it is.** The only way the filter has to use a correspondence it did not track itself.
- Matcher rig: a chosen frame is forced to be a keyframe and retained as a historical rig (6 dense columns).
- Point from a pixel: a point anchored in that rig, depth from the rig's stereo match where there is one.
- Matcher observation: the matching pixel of the current frame, with its own noise and a gate against the prediction.
- Input: a match file per recording; nothing in the code is specific to the matcher that wrote it.

**Last experiment (2026-11-26 / 27, the "reduced oracle" of the low-light plan).**
- Matches from LoMa (the loop-closure session's binary, TensorRT), computed offline.
- Query frames: about one every 2-3 s, the first frame with predicted blur below 1.5 px.
- Pairs: returns only (a former query at least 8 s older, within 10 m and 75 deg of viewing direction).
- Delivered at the query frame, delay 0: the ceiling of a matcher thread. Noise 0.9 px.
- Yield on sequence_4_11: 134 of 490 query frames had a partner, 45 489 observations of 35 918 points (9 892 with
  stereo depth); sequence_4_10: 155 of 618, 52 727 observations.

| official score, two samples | 4_11 night | 4_10 night | 2_11 day | 1_20 day |
|---|---|---|---|---|
| default (`build/srif_u6`) | 79.8 / 83.0 | 81.1 / 89.0 | 89.6 / 94.8 | 63.1 / 65.6 |
| matcher rigs with LoMa returns | 82.5 / 84.4 | 87.9 / 88.8 | 90.1 / 89.3 | 59.0 / 60.0 |
| control: rigs retained, no match accepted (one sample) | 87.1 | 81.8 | | |

**Why it is a no go so far** (for a LoMa matcher thread on returns, not for the mechanism).
- Night: mean +2.7, but the control without any match is +1.2 and the default's own samples differ by 3 and 8
  points. The gain does not separate from the spread [measured].
- Day: -2.5 on sequence_2_11, -4.9 on sequence_1_20 (both samples below both default samples) [measured].
- The matches carry little the filter lacks (step 1.0) [measured]:
  - pairs 2-30 s apart: the filter's causal relative pose fits the matches as well as the SLAM Dunk batch's;
  - returns: the available correction is about 0.05 deg and 1-2 cm;
  - every pair has a systematic error of 0.1-0.3 deg in rotation (3-4 formal sigmas), as large as the filter's own
    relative error, so the hoped-for tenfold gain in rotation is not there. Part of that floor is the camera
    extrinsics (pairs between different cameras have 2.5 times the floor of same-camera pairs at factory values).

**Not tried: where to start again.**
1. The gaps of the rig-side model: the observation in the old rig has no intrinsics columns and no parasitic-light
   shift. The shift is largest in bright daylight, so this is a candidate cause of the day loss [hypothesis, not
   tested].
2. Other sources of matches, first SLAM Dunk's SIFT tracks: the direct test of VI-BA's finding that SLAM Dunk's
   observations are worth 18 points more than ours on sequence_1_20 (our photometric points live 1 frame at night
   and 4 by day in the median, SLAM Dunk's tracks 3.2 s).
3. Chain pairs (2-10 s apart) in the filter: step 1.0 argued against them, so only returns were run.
4. Settings: a delivery delay (`MRDELAY`, not built), other noise values (0.7 / 1.2 px), stereo anchors off, the
   rig's own photometric points kept (`MRPHPTS=1`).
5. The dark test recordings (not run because of the day loss).
6. The GPU paths do not know the matcher points.
7. Matcher rigs active only where tracking is hard (user, 2026-11-27; section B3 item 3).

## B3. Ideas to revisit later (user, 2026-11-27)

Three ideas the user asked to keep for after the consolidation and the release documentation. Nothing is designed
or built; the "reading" lines are my interpretation of a one-line instruction and are to be confirmed before work
starts.

1. **Schmidt (consider) states to switch specific calibration components on and off.**
   - Idea: a calibration parameter that is "considered" keeps its uncertainty and its correlations in the filter but
     is not corrected by the measurements; each component (focal lengths, principal point, gyroscope matrix, time
     offsets, extrinsics ...) can then be estimated or only considered, and switched online.
   - Why: on some recordings a calibration state is not determined by the motion and absorbs other errors (set 3
     diagnosis, section B above: stopped by the user until this exists). Today the only choices
     are "state" (`CAL` tokens, with the hold and gradual opening of the safe start) or "constant".
   - Where it would go: `srif/core/src/calx.rs`, `cal.rs` (the calibration columns are the first dense columns), the
     solve in `optimize.rs` / `linearize.rs`.
   - Open before any work: how a considered column is handled in a square-root information form with points
     eliminated per point (the step must leave the column's value alone while its rows stay in the block); the rule
     that decides, per recording and online, what the motion determines.

2. **Rauch-Tung-Striebel (RTS) smoothing: a trajectory re-estimated backwards, at the linearization points.**
   - Idea (user's words: "RTS smoothing to recover a back-reestimated trajectory (at the linearization points)
     proceeding backward"): after the causal run, go backwards through what the filter kept and give every past
     frame the estimate that all later measurements imply, without re-linearizing.
   - My reading: when a frame is eliminated, the elimination produces the rows that tie it to what remains; today
     they are dropped. Kept on disk, they allow a back-substitution from the last frame to the first: the
     square-root form of the RTS pass. The result is the solution of the filter's own linear model (Jacobians at the
     linearization points fixed in the forward pass), not a new bundle adjustment.
   - Why: an offline-quality trajectory from the filter at small cost, to compare with SLAM Dunk's batch result and
     to show how much of the gap is causality and how much is the model.
   - Open before any work: the elimination here is not an exact marginalization where points are coupled (the
     weights `POL` split a row among the points to avoid fill-in, [DESIGN.md](DESIGN.md) section 3), and the latents compress
     what is kept, so what the backward pass can recover exactly has to be worked out first; the storage per frame.

3. **Matcher-rig points activated only where tracking is hard.**
   - Idea: use the matcher rigs (section B2) only in conditions where the front end's own tracks are short, such as
     low light, switched by a running statistic of the average track length.
   - Why: the last experiment gained at night (+2.7, inside the spread) and lost by day (-2.5, -4.9); the front
     end's points live 3 frames at night against 11 by day ([low_light.md](reports/low_light.md) 5.3), so the track length separates the
     two cases.
   - Open before any work: the statistic and its threshold (per frame, per camera, over which window); whether the
     rigs are still retained while inactive (the control with rigs and no matches moved the night score by +1.2);
     B2's list of what was not tried still applies, in particular the rig-side model gaps as a possible cause of the
     day loss.

## B4. Left out of the default profile, needing more study

Built and switchable, off in `profiles/aria.env`; each needs more evidence before it can join the default.

| item | what it is | switch |
|---|---|---|
| **Short retry of lost points** | a point the front end has just lost, with rows in the estimator, is looked for again by plain alignment from its predicted place in each of the next few frames | `PHRETRY=<n>` (with `PHRETRYD`, `PHRETRYW`) |
| **Corner candidates for new points** | the candidate of a cell is its pixel of largest corner response instead of its strongest gradient | `PHCANDCORN=1` |
| **Keyframes at sharp frames kept as matcher rigs** | the query frames of the matcher rigs, taken at sharp frames, are made keyframes and kept as rigs, switched on and off by the mean track length of the photometric points | `MR=1` with `MRAUTO=<T>`, `MRAUTOTAU`, `MRAUTOHYS`, `MRAUTORIG` (`MRPHPTS=1`: rigs that keep their points) |

## C. Loose ends (small, unexplained)

- R_04 / R_07: 5 s error worse with calibration states; cause not found.
- Why a focal length 0.3-0.8 px too long stalls the solver while one 1.7 px too short does not.
- Why starts with a calibration correction applied from frame 0 are more fragile.
- Three turn-test clips run away under several variants (R_12 clip 2, 2_11 clip 0, 1_20 clip 2).
- Tracker: residual 0.27 m difference to OpenCV tracks on TUM-VI outdoors1 not established.
- Points with unobservable depth are linearized; the "coupled" test in the point elimination is decided by rounding.
- Bridge: a short first segment is left out (`BRGDROPLEAD`). It could be kept by its own shape, placed against the
  next segment with soft (covariance-weighted) conditions at its end instead of exact ones.
- Bridge: no fall-back yet when the end conditions stay inconsistent (large chi-square, or the `baro` flag): the
  junction is flagged, the bridge is still applied.
- The points rule for lost tracking can keep the last seconds of a segment whose states are already wrong when the
  segment ends within the start phase (the accelerometer-bias rule is not evaluated there).
- Bridge: the stated vertical uncertainty of a placement is smaller than the differences to the barometer (before
  the barometric condition); the horizontal one has no such independent check.

## D. Retired

- **The C++ estimators** (`brk.cpp` here, `fast.cpp` in the main checkout) are retired by the user's decision of
  2026-11-24: all work continues in the Rust code (`srif/`). The sources stay in the repository as history and as
  the parity reference of the port (R_01 0.36 / 0.36 %, R_04 0.47 / 0.49 %, R_06 0.64 / 0.65 %, room1 0.031 /
  0.032 m, Rust / C++). They read only extracted PNG images, which are no longer kept: the Rust tracker and
  estimator read the `.vrs` directly (`srif/vrs`). To run the C++ code again, regenerate a recording's images with
  `tools/lamaria_vrs.py <vrs> <dir>`.
