# What was tried on the estimator, and what came of it (log, 2026-11-27; December added 2026-12-13)

One log of every line of work on the Rust estimator (`srif/`) that produced a result: the idea, how it was tested,
the numbers, the verdict, what was not tried, and where the code and the full report are. It is compiled from the
reports of the experiment directory, their status files, the READMEs of `srif/core` and of the four experiment
copies, and the commit messages. Nothing was run for it. Every number is copied from the file named next to it.

**Where things are.** This is the living copy (`srif/docs/tried.md`; until 2026-11-27 it was `report/tried.md` of
the experiment directory). A linked report is a dated copy in [reports/](reports/README.md). Paths starting with
`tools/`, `out/`, `build/` or `data/` are in the experiment directory `experiments/msckf_curvature_cpp/causal/
sliding_marg/real` of the repository (scripts, outputs and frozen binaries of the studies), not in the release folder
`srif/`; `srif/...` paths are from the repository root.

It is also the documentation of the code that the consolidation ([CONSOLIDATION.md](reports/CONSOLIDATION.md) at the repository root) does not
port. That code leaves the working tree but stays in git under the tag `srif-copies-2026-11-27` (to be set by the
consolidation, its step 7), paths `srif/core_rgb`, `srif/core_gen`, `srif/core_night`, `srif/core_mr`. Each item
below names the source file and function, so it can be found under the tag.

## How to read the numbers

- **Defaults.** The default since 2026-11-26 is plain `srif/run.sh`: binary `build/srif_u6`, profile
  `srif/profiles/aria.env`, start rule `VIARULE=2`. The default before it (2026-11-25) was `PROFILE=aria_v1
  VIARULE=1` with `build/srif_u5`. Older reports call that one "the current default"; in this log it is called
  **the previous default**. Several reports call the two D and K ([low_light.md](reports/low_light.md), [set4_scores.md](reports/set4_scores.md)): D = previous
  default, K = today's default. Before 2026-11-24 the runs used the **reference configuration** of `srif/run.sh`
  (`build/srif_u1`, no start alignment, no calibration states). Each item says which default its numbers were
  measured against.
- **Baselines since 2026-12-05** (items 40-66). The user's names: n.1 = `aria_v2` (the default above), n.2 = the
  consolidation of 2026-12-05, n.3 = n.2 + start fixes and the tracking-lost rule (2026-12-06), n.4 = n.3 + smoothed
  trajectories + `srif bridge` (2026-12-08), n.5 = n.4 + `BAJUMP` and the bridge's barometer and retry (2026-12-09),
  n.6 = n.5 + the RGB camera with its night gates, `RESTPH`, and ties across a revisit read from a file (an internal
  step), 6.1 = n.6 with the SIFT tracker inside the filter (2026-12-24, internal too), 6.2 = 6.1 with the tie
  switches of item 65 (2026-12-25, today's `srif/profiles/aria.env`; n.5's is `aria_v3.env`). Up to n.5 each has two runs per recording: N (SLAM cameras alone) and G (+ the RGB
  camera's keys of item 44), each instantaneous (`c`) and smoothed (`z`). From n.3 on the numbers are one sample per
  configuration on the eleven training recordings; only training numbers are given here.
- **Official score**: the LaMAria benchmark's score from its own code (`tools/lamaria_score.py`), 0-100 per
  recording, a diverged run counts 0. Two rounding samples are written `a / b`; the second differs only in rounding
  (`ROWCHUNKS=0`).
- **Run-to-run spread of the official score** (two runs that differ only in rounding):
  - 1-2 points per recording, up to about 5 (sequence_1_20: 85.7 / 91.0, [set1_scores_v2.md](reports/set1_scores_v2.md));
  - up to 2.4 on the recordings of [exposure.md](reports/exposure.md) 14.7, and sequence_2_11 alone 60.5-70.6 over seven
    configurations that differ only by rounding (same section);
  - about +-2 ([preintegration.md](reports/preintegration.md) 1.3);
  - at night more: the default's own two samples differ by 3.2 points on sequence_4_11 (79.8 / 83.0) and 7.9 on
    sequence_4_10 (81.1 / 89.0) ([low_light_research.md](reports/low_light_research.md) 2.2);
  - the keyrigs' two samples up to 3.8 ([reacquisition.md](reports/reacquisition.md) 1.6).
  A difference inside that spread is said to be so below.
- **Tests used throughout** (all on LaMAria recordings unless said):
  - **turn test** (`tools/turntest.sh`, [yaw_drift.md](reports/yaw_drift.md) 4): 28 clips of 41 s around turns, mean |error of the heading
    change| in deg against our SLAM Dunk batch run; rounding scatter about 0.005 deg on the mean;
  - **rate test** (`tools/ratetest.sh`, [steady_rate.md](reports/steady_rate.md) 4): 43 clips of 71 s without net rotation, heading rate in
    deg/min against the pseudo ground truth, read as paired differences; strata S (sunlit, exposure below 0.1 ms), L,
    D, N (night), B (glasses B);
  - **start test** (`tools/starttest.sh`, [startup.md](reports/startup.md) 2): 191 starts, counted "ran away / slow"; starts in the middle
    of a recording against our full-length run, first frames of a recording against our SLAM Dunk batch run, the
    pseudo ground truth or motion capture;
  - **path error** against our own SLAM Dunk batch run (`out/jobs/s4_path.py`, rigid fit, m), used on recordings
    without control points ([low_light.md](reports/low_light.md) 2); blind below about 1 m on 4_2, 4_3, 4_5.
- **Words.** VIO: visual-inertial odometry. ATE: absolute trajectory error (m). SLAM Dunk: the external system whose
  causal VIO and offline batch result we compare with. Glasses A and B: the two pairs of Aria glasses in LaMAria ([calibration_thermal.md](reports/calibration_thermal.md), head). A keyrig: a
  retained keyframe with its 6 dense columns. Sets 1, 3, 4: LaMAria's short, long and low-light challenges; set 3
  was run on a subset of 9 test + 2 training recordings ([set3_scores_v2.md](reports/set3_scores_v2.md)).

## Summary

### In the default (since 2026-11-26 unless said)

| item | verdict in a few words | switch / code | report |
|---|---|---|---|
| 1. Start alignment with grace time | 35 of 189 starts ran away before, 0 of 191 after; scores unchanged; default since 2026-11-24 | `VIA=10 VIAT=5 VIAFIT=5` (run.sh); `srif/core/src/start.rs` | [startup.md](reports/startup.md) 1-9 |
| 2. Start rules 1 and 2 | each fixed the one recording that diverged (1_4, 3_12) and changed nothing else; rule 2 in the default | `VIARULE=2` (run.sh); `start.rs` | [startup.md](reports/startup.md) 10, 11 |
| 3. Calibration states with a safe start | turn term removed, turn test 0.505 -> 0.198 deg; mean score unchanged when introduced; default since 2026-11-25 | `CAL=r0t0r1t1i0i1gm CALHOLD...` (aria.env); `calx.rs` | [calibration_thermal.md](reports/calibration_thermal.md), [consolidation.md](reports/consolidation.md) 4 |
| 4. Parasitic-light row time, fitted values | removes the sunlit negative heading rate; fitted values +5 to +11 points of mean score; default since 2026-11-25 (fitted values 2026-11-26) | `PLS*` (aria.env); `pls.rs`, `rs.rs` | [parasitic_light.md](reports/parasitic_light.md), [exposure.md](reports/exposure.md) 9, 14 |
| 5. Earth's rotation, vertical component | exact and free; -0.024 deg/min at night, nothing by day; not the steady rate | `EARTHLAT` (aria.env via latitude table) | [earth_rotation.md](reports/earth_rotation.md) |
| 6. Historical keyrigs (re-acquisition) | turn test 0.184 -> 0.085 / 0.070 deg; +22 % time; part of the candidate default that raised the scores clearly | `HIST=1 HISTGATE=20` (aria.env); `hist.rs` | [reacquisition.md](reports/reacquisition.md) |
| 7. Own photometric front end, `.vrs` reader | the base of every run since 2026-11-23 | `PHOTO`, `PHVRS`; `photo/`, `srif/vrs` | [frontend.md](reports/frontend.md) |

### Available as a switch, off by default

| item | verdict in a few words | switch / code | report |
|---|---|---|---|
| 8. RGB camera as a third camera | better on set 1; +80 % time; switched off at night by exposure; ported with a profile | `RGB=1 RGBUSE=3 RGBTRY=100 RGBTEMAX=10`; `core_rgb` v15 -> consolidated crate | [rgb_camera.md](reports/rgb_camera.md) |
| 9. General rig (N cameras by configuration) | bit-identical to the default; consistent in simulation with 3-4 cameras; becomes the base | `RIG=<file>`, `CAM<k>_*`; `core_gen` `rig.rs`, `timing.rs` | [general_rig.md](reports/general_rig.md) |
| 10. Cross-blurred alignment | night +3.4 (at the size of the spread), day +1.7 / +0.2; ported, default undecided | `PHXBLUR=1`; `core_mr` `photo/align.rs` `align_xblur` | [low_light_execution.md](reports/low_light_execution.md) |
| 11. Alignment log | diagnostic, leaves the estimate unchanged; ported | `LPALOG`; `core_mr` `photo/lplog.rs` | [low_light_execution.md](reports/low_light_execution.md) |
| 12. Matcher rigs (external correspondences) | no go so far for LoMa returns (night +2.7 inside the spread, day -2.5 / -4.9); ported, to be revisited | `MR=1`; `core_mr` `mr.rs` | [low_light_execution.md](reports/low_light_execution.md), [parked.md](parked.md) B2 |
| 13. Start fix for sequence_4_2 | 4_2 runs (1.30 / 1.28 m) where every configuration diverged; ported, to be checked on other starts | `RESTPH=1`; `core_night` `start.rs` | [lowlight/nightfix_study/nt_status.txt](reports/lowlight/nightfix_study/nt_status.txt) |
| 14. Start safety net | rescued sequence_3_12 under rule 1; never acts in a good start | `VIASN=10`; `start.rs` | [startup.md](reports/startup.md) 11 |
| 15. RC pre-integrator and IMU fields | parity with today's integrator, +10 % time | `PREINT=1`, `CAL` tokens `gs g2 ao gn an`; `pre/` | [preintegration.md](reports/preintegration.md) |
| 16. Thermal table as the mean of the states | equivalent within the spread to no table | `CALMEAN`, `CALMEANHOLD`; `calx.rs` | [calibration_thermal.md](reports/calibration_thermal.md), [consolidation.md](reports/consolidation.md) 4 |
| 17. Earth's rotation, horizontal part and Coriolis | nothing by day, little at night; needs north | `EARTH*`; `srif/core` | [earth_rotation.md](reports/earth_rotation.md) |
| 18. Kept points re-hosted (`REACQ=2`) | as good as the keyrigs on the turn test and two recordings; worse on sequence_4_11 at night | `REACQ=2`; `photo/mod.rs` | [reacquisition.md](reports/reacquisition.md), [frontend.md](reports/frontend.md) |
| 19. Re-acquisition only after 3 s | same turn test, 3 points lower at full length (inside the spread) | `HISTGAPMIN=30`; `hist.rs` | [reacquisition.md](reports/reacquisition.md) |

### Tried and not kept (code documented here only)

| item | verdict in a few words | switch / code (under the tag where removed) | report |
|---|---|---|---|
| 20. Information weights of the alignments | no go at W1 (-2.8 uncapped, +0.5 capped = default) | `PHWINFO`; `core_mr` `photo/track.rs` `View::info_w` | [low_light_execution.md](reports/low_light_execution.md) |
| 21. Blur weights of the SLAM cameras | isotropic, directional, threshold relaxed: none separates from the spread | `NTBLUR*`, `NTZB`; `core_night` `pls.rs`, `photo/track.rs` | [lowlight/nightfix_study/nt_status.txt](reports/lowlight/nightfix_study/nt_status.txt), [low_light_research.md](reports/low_light_research.md) 2.2 |
| 22. Blur weight of the RGB camera | better than plain RGB at night, below the run without RGB; isotropic, provisional | `RGBBLUR`, `RGBBLURM`, `RGBBLURL`; `core_rgb` `photo/track.rs` `View::rgb_wt` | [rgb_camera.md](reports/rgb_camera.md) 9.3, 9.5 |
| 23. Night matching variants | more short tracks did not help: median -9, noise-aware threshold diverged, 7 x 7 neutral | `NTZN`, `NTZDROP`, `NTMED`, `NTZLOG`; `core_night` `photo/night.rs`; `PHR=3` in core | [low_light_research.md](reports/low_light_research.md) 2.2 |
| 24. References chosen by blur | no go for (a) and (b); nothing built | (none) | [low_light_execution.md](reports/low_light_execution.md) B1 |
| 25. Exposure and gain metadata in the front end | neutral or worse, one divergence | `EXGAIN`, `EXSAT`, `EXZ`; `srif/core_expo` (git history) | [exposure.md](reports/exposure.md) 1-6 |
| 26. Corrected accelerometer time offsets | add nothing; worse on the night clips | `ta` pinned (`out/jobs/rt_wrap.sh RTTA=1`) | [exposure.md](reports/exposure.md) 15.4 |
| 27. Other start procedures, health check | none better than the alignment | `RESTART`, `STILL`, `VINIT`, `PHSTART`, `VEL0`; `srif/core_init` (git history) | [startup.md](reports/startup.md) 7 |
| 28. Inertial integration variants | the integration is good enough; nothing to gain | `srif/core_imu` (git history) | [imu_integration.md](reports/imu_integration.md) |
| 29. Calibration used other ways | feed-forward alone and tight law priors lose to plain states | `CALPIN`, `BGMEAN`; `calx.rs` | [calibration_thermal.md](reports/calibration_thermal.md) 1.3 |
| 30. Exposure-dependent image time (uniform) | either sign: no consistent gain | tracks `exT`, `tools/expo_retime.py` | [exposure.md](reports/exposure.md) 1.5, 4(e) |

### Parked or not finished

| item | state | where | report |
|---|---|---|---|
| 31. Steady heading rate (the remaining baseline) | a positive rate, the same in every class, cause not determined | - | [steady_rate.md](reports/steady_rate.md), [earth_rotation.md](reports/earth_rotation.md) |
| 32. Set 3 diagnosis: calibration per recording | stopped by the user 2026-11-26 | - | - |
| 33. Matcher thread, W2 / W3, B3, delay arm | not started (gated out) | - | [low_light_plan.md](reports/low_light_plan.md), [low_light_execution.md](reports/low_light_execution.md) |
| 34. Lifted points; single precision; GPU paths | functional, parked | `LIFT`; feature `f32`; `srif/gpu` | [parked.md](parked.md) A |
| 35. Smaller items parked by the user | see [parked.md](parked.md) | - | [parked.md](parked.md) |

### Studies that changed no code

| item | what it established | report |
|---|---|---|
| 36. Drift analysis of the long recordings | the error is heading, made in a few fast turns | [drift_analysis.md](reports/drift_analysis.md) |
| 37. Heading drift in turns, the turn test | the turn term is calibration that moves with temperature | [yaw_drift.md](reports/yaw_drift.md) |
| 38. Low light: set 4 diagnosis | the old default's night loss was a heading drift; front end loses points to the correlation test | [low_light.md](reports/low_light.md), [set4_scores.md](reports/set4_scores.md) |
| 39. Initialization survey | how other systems start; input to item 1 | [init_survey.md](reports/init_survey.md) |

### December 2026: baselines n.2 to n.5, the batch comparison (items 40-48)

| item | verdict in a few words | switch / code |
|---|---|---|
| 40. Consolidation of 2026-12-05 (n.2): label-map sky rule, cross-blur | training eleven 81.9 -> 83.8 (two samples), all of it from the elevation sky rule off; the label maps move recordings, not the mean; without label maps the profile keeps the elevation rule | `SEM*`, `SEMDELAY`, `SEMLIVE`, `PHXBLUR=3` (aria.env) |
| 41. Starts and divergence (n.3, n.5) | every start of sets 1-4 holds; a segment ends when tracking is lost (finite well-tracked points) or the accelerometer bias jumps; no speed limit | `SEMSTART`, `VIASN`, `TRKPTS=10`, `BAJUMP=0.12`; `restart.rs` |
| 42. Smoothed trajectories (n.4) | +0.7 on the training eleven (never lower), no gain elsewhere: the score is set by slow drift | `RTS`, `srif smooth`; `rts.rs`, `smooth.rs` |
| 43. The bridge across tracking losses (n.4, n.5) | a two-ended one-IMU solve places the next segment to metres where the held splice was tens of metres off; barometer, retry and optional GPS prior | `srif bridge`, `BRG*`; `bridge.rs` |
| 44. RGB camera on n.3 | +4.4 on the training mean, lower on two recordings; shifts the heading rate | `RGB=1 RGBUSE=3 RGBTRY=100 RGBTEMAX=10`, `CAL` + `r2t2i2` |
| 45. Logs for a batch version of the filter | observation, use and ingestion logs; the filter's cost evaluated at a stored state; the second inertial path's noise fixed | `OBSLOG`, `OBSLOGFULL`, `OBSUSE`, `INGLOG*`, `srif evalmodel` |
| 46. Filter against a batch on the same model | the frozen rows match the batch's residuals; raw window, elimination rule, latents do not explain the batch's heading shift | `NR`, `POL`, `LAT`, `FEJ` |
| 47. Parasitic-light variants | the model is worth 5 points on R_12; without smear attenuation t0 does not matter and eps 1/100 scores higher, but one run's noise is that large; a refit against control points is next | `PLS*` |
| 48. Longer tracks from SLAM Dunk's SIFT stage (batch input) | best input to the batch by day, not at night; stopped by the user | `out/sift` (scripts) |

### December 2026: towards baseline 6.2 (items 49-66; the parts of 6.2 and the outcome of its options)

| item | verdict in a few words | switch / code |
|---|---|---|
| 49, 51. The RGB camera at night, selected by predicted blur | up to 15 ms of exposure with a gate per point; in 6.2 | `RGBTEMAX=15 RGBBLURP=1.5 RGBBLURTE=10`, `GATEAUX=1 GATEAUXTE=10` |
| 57. A start at rest slides along tilt and accelerometer bias | no photometric points until the device moves; in 6.2 | `RESTPH=1` |
| 58, 59. Losses and bridges on vehicles | a longer window is no improvement; the bridge's vehicle ends are off | `TRKPTSWINRUN`, `BRGBAROV`, `BRGENDV` |
| 61. Strictly causal ties across a revisit | sequence_2_11 84.9 -> 93.3, R_13_15cp 91.8 -> 96.2 (means of four samples); in 6.2 | `PLACE=2`; `place.rs` |
| 62. The SIFT tracker in Rust inside the filter | no resolved difference from the rows of a file; in 6.2 | `LIVESIFT=1`; `livesift.rs`, `srif/sift` |
| 63. Speed | two rounds, output bit-identical | |
| 64. Which place rigs stand | the thinning on a fixed clock is no better in the mean; off | `LIVESIFTOPT`, `PLACEWAIT` |
| 65. A tie point's pixel in its place rig | estimated intrinsics and parasitic-light shift: sequence_2_12 55.6 -> 63.9 (means of four samples), not resolved over the thirteen recordings; in 6.2 | `PLACEINTR=1 PLACEPLS=1` |
| 66. The epipolar segment of a point with uncertain depth | the width from the pose uncertainty changes nothing on the glasses; off | `PHTEPI`, `PHTEPIU` |

---

## In the default

### 1. Start alignment with grace time (`VIA=10 VIAT=5 VIAFIT=5`)

- **Idea.** Starts ran away because the velocity was started at zero while the wearer moved. Before the first solve,
  align the first second of corner tracks with the inertial samples to get the velocity and tilt of the first frame;
  wait up to 5 s for an alignment that passes its tests.
- **Test.** Start test (191 starts), full-length runs of the 11 training recordings, R_01..R_07, TUM-VI; against the
  reference configuration ([startup.md](reports/startup.md) 1).
- **Numbers.** Ran away / slow (slow counted on the mid-recording and TUM-VI starts): reference 35 / 1 of 189,
  `VIA=10 VIAT=5 VIAFIT=5` 0 / 0 of 191 ([startup.md](reports/startup.md) 1.6).
  Full length, mean of the eleven training recordings: 60.6 with the alignment, reference 61.2: unchanged within the
  spread (2-3 points per recording; sequence_4_10 alone 73.5-83.1). sequence_1_10, lost before, runs to the end
  ([startup.md](reports/startup.md) 1.7); on set 1 that is the only change beyond the spread
  ([set1_scores_v2.md](reports/set1_scores_v2.md), notes).
- **Verdict.** Default since 2026-11-24 (`srif/run.sh`).
- **Caveats.** The trajectory starts 1.0 s after the first frame (median; at most 4.5 s). `VIAFIT=5` was chosen on one
  start (M024) and is scored by the test set that chose it ([startup.md](reports/startup.md) 9). Biases are not estimated in the
  alignment; the scale in 1-1.5 s is the weak point.
- **Not tried.** A longer window with more than five numbers was not built ([startup.md](reports/startup.md) 1.11); the stereo points in
  the alignment.
- **Code.** `srif/core/src/start.rs` (`via`, `via_gn`, `via_cost`, `Brk::via_set`), `optimize.rs` `add_frame`,
  `main.rs` `run` / `run_from` ([startup.md](reports/startup.md) 8). From copy `core_init` (removed, git history).

### 2. Start rules 1 and 2 (`VIARULE=1`, `VIARULE=2`)

- **Idea.** Rule 1: start at rest only with little parallax and a second sign of standing; otherwise use the grace
  time. Rule 2 adds a speed bound (3 m/s) and takes only plausible candidates at the end of the grace time.
- **Test.** The recordings that diverged, the 191-start test, turn-test clips, full set 1 and set 3 subset, two
  samples, bit comparisons ([startup.md](reports/startup.md) 10, 11).
- **Numbers.** Rule 1: sequence_1_4 with the Aria profile from diverged to running in both samples; 191 starts: 0
  ran away before and after ([startup.md](reports/startup.md) 10.1). Rule 2: sequence_3_12 from diverged to running in both samples;
  every other start, clip and the 60 full-length runs of set 1 and the set 3 subset bit-identical
  ([startup.md](reports/startup.md) 11.1).
  Measured against the default of the day (rule 1: the Aria profile of 2026-11-25; rule 2: `srif_u5`, rule 1).
- **Verdict.** Rule 2 in the default since 2026-11-26.
- **Caveats.** In-sample: the 3 m/s bound was chosen after seeing sequence_3_12 and the starts of the start test; no out-of-sample
  start reaches the changed code ([startup.md](reports/startup.md) 11.1 item 6).
- **Code.** `srif/core/src/start.rs`, merged from copy `core_start` ([merge_three.md](reports/merge_three.md)).

### 3. Calibration states with a safe start

- **Idea.** Focal lengths and the gyroscope matrix as filter states; keep them at factory values until the gyro bias
  settles (at least 2 s), then let the prior variance in over a minute.
- **Test.** Turn test (three samples), full-length runs, cold starts of 22 recordings, set 1 on stored observations,
  TUM-VI; against the reference configuration ([calibration_thermal.md](reports/calibration_thermal.md) 1, 6.2).
- **Numbers.** Turn test 0.505 -> 0.280 deg with the cold-start procedure inside each clip, 0.198 as a running filter
  (oracle calibration 0.195); turn term at full length 0.28 -> 0.08 deg per turn (mean over eight training
  recordings: R_11_5cp, R_12_10cp, sequence_1_19, 1_20, 2_11, 3_17, 3_18, 4_11); at full length the ATE of the
  eleven training recordings fell and the mean score did not change: gains on R_12, 1_19, 3_17 and losses on
  sequence_1_20 and 4_10, where the reference's turn term had cancelled the steady rate ([calibration_thermal.md](reports/calibration_thermal.md) 1.4, 5.3, 6.2). Merged
  with the start alignment (SC): the same mean score and ATE ([merge_start_calibration.md](reports/merge_start_calibration.md)). On TUM-VI plain states
  cost 0.3-0.8 m on two outdoor sequences, so they stay off there.
- **Verdict.** In the default since 2026-11-25, without a thermal table (item 16), on LaMAria only
  (`RP_LAMARIA_ONLY=CAL`).
- **Not tried / open.** Principal point and distortion as states ([parked.md](parked.md) B). Gyroscope matrix ablation on today's
  default: without it no significant change on the test recordings of set 1 and of the set 3 subset (training: set 1
  81.9 against 81.3, set 3 87.0 against 85.4), reduced to its scales the same as the default; kept because the full
  sensor model is the baseline ([set1_scores_v2.md](reports/set1_scores_v2.md), [set3_scores_v2.md](reports/set3_scores_v2.md)).
- **Code.** `srif/core/src/calx.rs` (`setup_start`, `CalX::bg_settled`, `calx_mean_to`), `cal.rs`; switches table in
  [calibration_thermal.md](reports/calibration_thermal.md) 7. From copy `core_cal` (removed; branch `thermal-cal-states`).

### 4. Parasitic-light row time, with the fitted values (`PLS*`)

- **Idea.** The OV7251 SLAM cameras keep collecting light while a row waits for readout, so at short exposures the
  bottom rows look later. Give every observation its own time, D(row, exposure), with the inertial samples integrated
  around the stamp.
- **Test.** Row-band time offsets without the estimator, the estimator's residuals, turn test, rate test,
  full-length runs ([parasitic_light.md](reports/parasitic_light.md)); combined with S, C and E in [consolidation.md](reports/consolidation.md); values fitted to the
  timing data in [exposure.md](reports/exposure.md) 14.
- **Numbers.** First values (eps 1/65, t0 1 ms, smear 1.2 px), against the calibrated configuration: turn test and
  above all its daylight clips of glasses A clearly better; mean score of ten recordings higher, single recordings
  moving both ways ([parasitic_light.md](reports/parasitic_light.md) 1.4, 1.5). In the consolidation (two samples): SCPE against SC better on the
  turn test, the mean score and the ATE; worse beyond the spread on sequence_2_12, R_13_15cp, 1_20 and R_11_5cp
  ([consolidation.md](reports/consolidation.md) 2). Fitted values (gap 0.35 ms, eps 1/89,
  photometric smear 0.8 px) against the previous default: mean score of four recordings 71.8 / 72.6 -> 77.2 / 79.5,
  four more 59.7 -> 70.6 (one sample); turn test worse on the sunlit clips of glasses A (+0.052 +- 0.017 deg); the gain
  and the loss both come from the smear length ([exposure.md](reports/exposure.md) 14.7). Set 1: about the same on the recordings
  where both ran; sequence_1_15 diverged at its start (fixed by rule 2) ([set1_scores_v2.md](reports/set1_scores_v2.md)). Set 3 subset:
  better ([set3_scores_v2.md](reports/set3_scores_v2.md)).
- **Verdict.** In the default (first values since 2026-11-25, fitted values since 2026-11-26). At night it is inactive
  (0.004 px mean shift with the fitted values; `PLS=0` neutral within the spread, [low_light.md](reports/low_light.md) 5.6).
- **Not tried.** eps and t0 as states (barely observable, [parasitic_light.md](reports/parasitic_light.md) 8); the smear length of the corner
  tracks (5 px, never measured); the low-brightness simplification ([parked.md](parked.md) B); a middle smear length 1.0
  ([exposure.md](reports/exposure.md) 14.7).
- **Code.** `srif/core/src/pls.rs`, `rs.rs`; from copy `core_pls` (removed 2026-11-25, git history).

### 5. Earth's rotation, vertical component (`EARTHLAT`)

- **Idea.** Is the steady heading rate the Earth's rotation? Model it in the gyroscope (full vector with north from
  the survey, and Coriolis).
- **Test.** Gyroscope samples against reference attitudes; injected world-fixed rates; full-length runs on fixed
  observations; rate test ([earth_rotation.md](reports/earth_rotation.md)).
- **Numbers.** The Earth's rate is in the samples with the right sign and size, but it changes our heading rate by
  only -0.004 +- 0.001 deg/min (sunlit A), -0.002 (B), -0.024 +- 0.006 (night) on the rate test ([earth_rotation.md](reports/earth_rotation.md) 1.1, 6.2). In the
  consolidation E on top of P: night scores higher on both night recordings, nothing beyond the spread by day
  ([consolidation.md](reports/consolidation.md) 3).
- **Verdict.** The vertical component is in the default (exact, free). It is not the steady rate.
- **Caveat.** sequence_4_10's cold start was lost with the full vector unless the start alignment is on
  ([earth_rotation.md](reports/earth_rotation.md) 1.10).
- **Code.** `srif/core` (merged from copy `core_earth`, removed 2026-11-25); latitude table
  `srif/profiles/aria_latitude.txt`.

### 6. Historical keyrigs (`HIST=1 HISTGATE=20`)

- **Idea.** Keep one keyrig per 45 deg of viewing direction (at most 8) with the points it holds, and observe a point
  that is found again from the keyrig that saw it, so a turn is closed.
- **Test.** Simulation, turn test, rate test, five recordings at full length; against the previous default
  (`srif_u5`) ([reacquisition.md](reports/reacquisition.md)).
- **Numbers.** Turn test 0.184 -> 0.085 / 0.070 deg; training recordings at full length: set 3 71.7 -> 82.4, 60.7
  -> 82.0, far outside the spread; set 1 gains of 2-4 inside it; +22 % time per frame
  ([reacquisition.md](reports/reacquisition.md) 1, 6.5, 6.6). The candidate default (fitted row time + rule 2 + keyrigs): clearly better
  than the previous default on the test recordings of set 1 and of the set 3 subset; training set 1 81.3 against
  76.2, set 3 85.4 against 66.4 ([set1_scores_v2.md](reports/set1_scores_v2.md), [set3_scores_v2.md](reports/set3_scores_v2.md)),
  night training 85.0 / 81.4 against 55.5 / 55.7 ([low_light.md](reports/low_light.md) 1.1). [low_light.md](reports/low_light.md) attributes the night gain to
  the re-acquisition (the old default's night heading drift of +0.14 / +0.17 deg/min becomes -0.01 / +0.00).
- **Verdict.** In the default since 2026-11-26. The share of the keyrigs alone in the set means was not separated.
- **Open.** The rate test's sunlit shift of -0.13 deg/min with every form of re-acquisition;
  `REACQ=2` (item 18) never run on the full sets; fewer keyrigs ([parked.md](parked.md) B); returns after minutes (`HISTAGE`).
- **Code.** `srif/core/src/hist.rs`, `histsim.rs`; from copy `core_hist` (removed 2026-11-26).

### 7. Own photometric front end and the `.vrs` reader

- **Idea.** The estimator makes its own photometric points (patch alignment, stereo, epipolar search) in addition to
  the corner tracks; later the images are read from the `.vrs` directly.
- **Numbers.** On the C++ bracket estimator, R_01_easy error per 5 s window 0.96 % with corner tracks alone, 0.50 %
  with the own front end (reference logs 0.52 %); one run each ([frontend.md](reports/frontend.md)). The `.vrs` reader is pixel-, track-
  and trajectory-identical to the PNG route (commit d15c2cb).
- **Verdict.** The base of every run since the Rust port (2026-11-23).
- **Code.** `srif/core/src/photo/`; `srif/vrs`.

---

## Available as a switch, off by default

### 8. RGB camera as a third, rolling-shutter camera (`RGB=1 ...`)

- **Idea.** Use the Aria RGB camera (10 Hz, rolling shutter, own stamps) as a third camera: observations at the
  frame's pose moved by the inertial samples to each row's time; RGB extrinsics and focal length as states.
- **Test.** Simulation; turn and rate tests; five recordings at full length; then set 1 (18 test + 2 training),
  two samples; against today's default ([rgb_camera.md](reports/rgb_camera.md)).
- **Numbers.** First round: turn test 0.096 -> 0.080 deg, rate test -15 %, score 84.9 -> 88.8, almost all of it
  R_12_10cp (75.0 -> 91.3); at night RGB observations lose (sequence_4_11 81.4 -> 74.7) ([rgb_camera.md](reports/rgb_camera.md) 1.3).
  Second round, recommended `RGB=1 RGBUSE=3 RGBTRY=100 RGBTEMAX=10` at 10 Hz, time offset -2.5 ms and readout 5 ms
  fixed: five recordings 88.6 against 84.9; set 1 **clearly better**: better than the default on most test
  recordings, worse beyond the scatter on 1_1, 1_14 and 1_15, not explained (training 1_19: 93.2 / 91.7 against
  94.6 / 96.1; 1_20: 84.3 / 84.1 against 66.1 / 68.4); with the factory offset 0 less so
  ([rgb_camera.md](reports/rgb_camera.md) 9.1, 9.4). Cost +80 % per frame (9.7).
  `RGBTEMAX=10` drops images exposed longer than 10 ms: at night 99.3-100 % of them, so RGB is off there (9.5).
- **Verdict.** Ported into the consolidated crate from v15 as a switch, off by default, with a profile
  `srif/profiles/aria_rgb.env` ([CONSOLIDATION.md](reports/CONSOLIDATION.md) 3, step 2). Its default is to be decided by the training rerun with
  and without RGB ([CONSOLIDATION.md](reports/CONSOLIDATION.md) 6).
- **Not tried / not settled.** The readout (5.36-5.39 ms from the filter, 4.1-4.3 ms from the images, 5.0 documented:
  [rgb_camera.md](reports/rgb_camera.md) 1.5); the RGB position; the directional blur covariance (item 22); RGB on set 3; why 1_1, 1_14,
  1_15 lose. Lower rate (`RGBSTEP`; `CAM2_STEP` in the general rig): 5 Hz keeps the clip-test gains but loses
  sequence_2_11 in both samples, 2.5 Hz keeps nothing (9.1 item 3).
- **Code.** `srif/core_rgb/src/rsc.rs`, `vrs_rgb.rs` (reader of the RGB records, moved into `srif/vrs`), frozen
  `out/jobs/rg_bin/v15`.

### 9. General rig: N cameras by configuration (`RIG=<file>`)

- **Idea.** Describe the cameras by rig files (up to 8 cameras; per camera shutter, readout, time offset as state or
  constant), with one observation-time path through one motion table per frame.
- **Test.** Bit comparisons against `srif_u6` and `core_rgb` v10, regression suite, simulation with 3 and 4 cameras
  ([general_rig.md](reports/general_rig.md)).
- **Numbers.** Bit-identical to `build/srif_u6` with the Aria rig (R_01_easy, sequence_2_11, 3_12, room1); RGB run
  identical except 1e-10 m on the last pose (explained). Simulation, 6 seeds: consistent (normalized estimation error
  squared, NEES, position 2.0-2.9, attitude 2.6-3.3; ignoring the times 12000-15000);
  offsets and readouts recovered to 0.06-0.22 ms from starts 2-20 ms off ([general_rig.md](reports/general_rig.md) 1).
- **Verdict.** Becomes the base of the consolidated crate ([CONSOLIDATION.md](reports/CONSOLIDATION.md) 3).
- **Not general yet.** More than two primary cameras, cameras 0 and 1 from their own calibration files and in the
  corner tracker, GPU paths with timed cameras, lifted points with timed cameras, a time state in the `shift` form,
  per-camera blur weighting ([general_rig.md](reports/general_rig.md) 1.6).
- **Code.** `srif/core_gen/src/rig.rs`, `timing.rs`; frozen `out/jobs/gen_bin/i5`.

### 10. Cross-blurred alignment (`PHXBLUR=1`)

- **Idea.** At night a 5 x 5 template from one frame is matched against a patch smeared differently by head rotation
  over the 14 ms exposure. Smear the template with the target's kernel and the image with the host's (kernels from the
  frame's rotation over the exposure), so both carry the same blur.
- **Test.** 3000 frames of sequence_4_11 by blur class; full length on the night training pair and two day
  recordings, two samples; dark test recordings by path error; against today's default K ([low_light_execution.md](reports/low_light_execution.md)).
- **Numbers.** Correlation-test losses 28.1 % -> 21.7 %, 6.5 % more observations kept; unit test bias 0.016 px against
  0.127 px. Official score: 4_11 85.7 / 83.1, 4_10 87.7 / 90.0 against 79.8 / 83.0, 81.1 / 89.0: night mean 86.6
  against 83.2 (+3.4); day 2_11 93.0 / 94.8 against 89.6 / 94.8 (+1.7), 1_20 66.5 / 62.6 against 63.1 / 65.6 (+0.2).
  Dark test path error better on 4_3 and 4_5, better or equal on 4_7 (0.267 / 0.300 against 0.411 / 0.299 m), 0.03 m
  worse on 4_6, 4_2 diverges as K does. Cost 41.4 ms against
  ~36-38 ms per frame (rough) (`lp_status.txt`, gate B2).
- **Verdict.** The one low-light result that holds up, but the night gain is about the size of the run-to-run spread
  (K's own samples differ by 3 and 8 points). Every B2 night sample is at or above K's second-best sample. Ported as a
  switch, off; its default is to be decided by set runs ([CONSOLIDATION.md](reports/CONSOLIDATION.md) 6, item 3).
- **Not tried.** B3 (whatever blur term is left after B2; the plan built it on W1, which failed). After B2 the residual
  still grows with blur along the motion (0.19 -> 0.34 px) more than across (0.19 -> 0.25 px).
- **Code.** `srif/core_mr/src/photo/align.rs` `align_xblur`; `photo/track.rs` (the `o.xblur` branch of the
  alignment); `PPt::tm`, `PPt::vh` (`photo/mod.rs`); frozen `out/jobs/lp_bin/m6`.

### 11. Alignment log (`LPALOG`, `LPALOGN`)

- A diagnostic: per photometric alignment of every n-th frame, 20 numbers (the alignment's zero-mean normalized
  correlation, rms, gradient matrix, template
  contrast, distance from the prediction, ...). With it on, the full 4_11 and 2_11 trajectories equal the stored
  default runs. It carried W0, B1 and B2. Ported as a diagnostic switch. Code `srif/core_mr/src/photo/lplog.rs`.

### 12. Matcher rigs: external correspondences in the filter (`MR=1`)

This is section B2 of [parked.md](parked.md), carried in full (user, 2026-11-27: to be revisited after the consolidation).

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
7. Matcher rigs active only where tracking is hard, switched by the average track length (user, 2026-11-27;
   [parked.md](parked.md) B3 item 3).

**Code** (added here). `srif/core_mr/src/mr.rs` (head of the file: the switches `MR`, `MRSRC`, `MRN`, `MRRAD`,
`MRGAPMIN`, `MRANG`, `MRHISTN`, `MRGATE`, `MRMINH`, `MRRATIO`, `MRMAXP`, `MRSIG`, `MRSTEREO`, `MRSTGATE`, `MRRHOSD`,
`MRPHPTS`, `MRLOG`); `HistRig::mr` and `Win::hist_anchor_px` in `hist.rs`; unit test `hist::tests::anchor_px_rows`.
The 2 x 2 whitening of an observation (`Ob { w, k, d }`, `points.rs`) stays only if the matcher observations need it
([CONSOLIDATION.md](reports/CONSOLIDATION.md) step 4). Match-file tools: [lowlight/execution_study/lp_mrplan.py](reports/lowlight/execution_study/lp_mrplan.py), `lp_mrfile.py`, `lp_loma.sh`.

### 13. Start fix for sequence_4_2 (`RESTPH=1`)

- **Idea.** sequence_4_2 (night) diverged from its start in every configuration. The cause found: photometric points
  made while the wearer still stands at rest after a start at rest (2.5 s, looking down at a phone; at night 3.5 %
  of new points get a stereo depth). Hold the photometric front end until the inertial samples show motion (largest
  rate less bias above `RESTW` 0.25 rad/s, or accelerometer sd above `RESTA` 0.5 m/s2, or after `RESTMAX` 10 s); the
  corner tracks are used as before.
- **Test.** sequence_4_2 full length, two samples; the 191-start test with the switch off and on; the at-rest starts
  of the set runs (60 frames); against today's default (`nt_status.txt`, 14:45 and 16:20 blocks).
- **Numbers.** sequence_4_2: path error against SLAM Dunk batch 1.30 / 1.28 m (before: diverged in all four runs; SLAM
  Dunk VIO 7.4 m), largest speed 1.86 m/s. Start test: 171 of 191 identical, 20 differ (all starts at rest with a
  hold of 0.2-4.3 s); ran away 0 -> 0; on the 20 the median change of errors is about 0 (better 9,
  worse 11; largest worse M049 0.49 -> 0.77 m, largest better M045 0.25 -> 0.16 m). Switch off = `srif_u6` bit for
  bit (390 poses of 4_2). Also found: SLAM Dunk's VIO diverges on 4_2 as well at its own cadence; only its 20 Hz
  recovery attempt runs.
- **Verdict.** Ported as a switch, off; to be validated on starts beyond sequence_4_2 ([CONSOLIDATION.md](reports/CONSOLIDATION.md) 3, 5).
- **Not settled.** The full-length set runs of the changed at-rest starts (1_13, 1_1, 1_2, 1_5, 1_6, 3_1, 3_2, 3_3,
  3_5) were queued (`out/jobs/nt/lR.list`); no result of them was found.
- **Code.** `srif/core_night/src/start.rs` `Brk::rest_hold_on`, `rest_hold_step`; the hook in `optimize.rs`
  (`rest_hold`, around line 558); field `rest_ph` in `brk.rs`; frozen `out/jobs/nt_bin/v1`.

### 14. Start safety net (`VIASN=10`)

- Within s seconds of the filter's start a speed above 4 m/s restarts the run from that frame (at most 2 times). With
  rule 1 it rescued sequence_3_12 (both samples ran to the end); it never acts in a measured good start (largest early speed 2.44 m/s
  over 382 start-test runs). Recommended as a second line behind rule 2, resting on one case ([startup.md](reports/startup.md) 11.1). In
  `srif/core` (`start.rs`), off.

### 15. RC pre-integrator and the further IMU fields (`PREINT=1`, `CAL` tokens `gs g2 ao gn an`)

- **Idea.** VI-BA's pre-integration (Rust port) as the inertial factor, with every calibration field of its model as
  an optional state.
- **Numbers.** Parity with today's integrator: turn test 0.184 / 0.190 (today) against 0.186 / 0.186 and 0.186 / 0.190;
  benchmark score of four recordings 71.0 / 71.6 against 71.6 / 71.3 and 72.9 / 73.2 (spread about +-2); +10 % time
  per frame ([preintegration.md](reports/preintegration.md) 1.3, 1.6). The sample-time convention matters for both integrators: half a sample
  early costs +0.013 / +0.013 deg on the turn test (1.4). Fields: on 5 minutes of two recordings every field stays far
  inside its prior (0.02-0.36 prior sigmas), ATE moves by -0.009..+0.007 m (8.4).
- **Verdict.** Kept as a switch, off: no accuracy gain, +10 % time. Measured against the previous default.
- **Known defect.** `ao` together with `gm` or `am` is refused (their columns are 33 % off with `ao` open,
  [preintegration.md](reports/preintegration.md) 8.5; [merge_three.md](reports/merge_three.md) 5).
- **Code.** `srif/core/src/pre/` (merged from copy `core_pre`).

### 16. Thermal table as the mean of the calibration states (`CALMEAN`, `CALMEANHOLD`)

- Thermal laws fitted on 12 recordings with a thermometer and the batch calibration (10 of glasses A, 2 of B): focal
  length +0.035 / +0.037 px/K (left / right camera) on glasses A, +0.010 / +0.009 px/K on the two recordings of B;
  gyro scale device-specific with opposite signs ([calibration_thermal.md](reports/calibration_thermal.md) 1.2). As the mean of the states: equivalent to no
  table (turn test 0.198) within the run-to-run spread on the turn test and four training recordings
  ([consolidation.md](reports/consolidation.md) 4). The default uses no table (tables exist only for the training recordings). The law as a
  feed-forward without states: item 29. Code `srif/core/src/calx.rs` (`CalX::mean_of`, `calx_mean_to`); tables made by
  `out/jobs/tc_mean.py`.

### 17. Earth's rotation, horizontal part and Coriolis

- With north from the survey: the horizontal part does nothing by day and little at night; north could be had
  from the magnetometer or GPS but is not worth building for the heading
  ([earth_rotation.md](reports/earth_rotation.md) 1.9). Switches in `srif/core`, off.

### 18. Kept points re-hosted (`REACQ=2`)

- **Numbers.** On the C++ estimator (R_01..R_03, one run each) re-acquisition lowered the ATE but raised the 5 s error
  on all three recordings: not a net gain ([frontend.md](reports/frontend.md)). On the turn test and two recordings it equals the keyrigs:
  turn test 0.074; sequence_1_19 97.6, 3_17 80.2 against the keyrigs' 96.7 and 82.4 / 82.9; cost +15 % on short clips,
  70-80 ms per frame at full length against 61-68 ([reacquisition.md](reports/reacquisition.md) 1.4, 6.5). At night in place of the keyrigs:
  sequence_4_11 70.3 / 70.9 against 79.8 / 83.0, 4_10 88.6 (one sample) against 81.1 / 89.0
  ([low_light_research.md](reports/low_light_research.md) 2.2).
- **Verdict.** Off. Never run on the full sets. Code `srif/core/src/photo/mod.rs` (`REACQ`, `GAPMAX`).

### 19. Re-acquisition only after 3 s out of view (`HISTGAPMIN=30`)

- Turn test the same (0.084) with half the re-acquisitions; 3 points lower at full length on the two recordings run
  (96.7 -> 93.7, 82.4 -> 79.3), inside the keyrigs' spread; removes one disturbed rate-test clip
  ([reacquisition.md](reports/reacquisition.md) 1.6). Off. Code `srif/core/src/hist.rs`.

---

## Tried and not kept (code documented here only)

### 20. Information weights of the photometric alignments (`PHWINFO=1`)

- **Idea.** Every photometric observation is weighted as 0.3 px whatever its patch. Use the alignment's own 2 x 2
  gradient matrix with the image noise as the observation's information (Cramer-Rao), so low-contrast and smeared
  patches count less, and only then admit low-contrast patches by a noise test (plan steps W0-W3).
- **Test.** W0 on logs of default runs; W1 at full length on the night training pair, two samples; against today's
  default K ([low_light_execution.md](reports/low_light_execution.md), `lp_status.txt` gates W0, W1).
- **Numbers.**
  - W0 (go): the residual sigma grows with the sigma predicted from the gradient matrix, 0.14 -> 0.36 px across the
    deciles; fit slope 1.20 / 1.13, floor 0.18 / 0.16 px at night (day 1.24 / 0.88, 0.15 / 0.13; the day noise is
    extrapolated, not measured).
  - W1 (floor 0.165 px, slope 1.13), official score: uncapped 4_11 71.3 / 75.3, 4_10 90.7 / 84.2, mean 80.4 (-2.8);
    capped at today's weight 76.6 / 86.1, 88.5 / 83.4, mean 83.7 (+0.5) against K's 83.2. Under the uncapped weights
    the whitened residuals run 0.57 -> 1.21 across the deciles: the residuals follow the weights. The capped arm is K
    apart from the top decile. Time 36.5 ms against about 36 ms.
  - W2 pre-check (offline on K's log): the plan's noise test would reject 44 % of today's accepted alignments, almost
    all high-contrast patches whose residual is misfit, not noise.
- **Verdict.** No go at W1 for this configuration (no arm has flat residuals and a score not below K - 1). W2 and W3
  not started. Not ported ([CONSOLIDATION.md](reports/CONSOLIDATION.md) 3).
- **Not tried.** A daytime W1 check; W2 redesigned as an extra acceptance route for low-contrast patches only
  (suggested in `lp_status.txt`); other floor / slope / scale values; the GPU paths (they do not know the 2 x 2
  weight).
- **Code (under the tag).** `srif/core_mr/src/photo/track.rs` `View::info_w` (called where an alignment becomes an
  observation); parameters `PHWINFO PHWA PHWB PHWSC PHWCAP PHWSMAX` in `photo/mod.rs` (fields `winfo`, `w_a`, `w_b`,
  `w_sc`, `w_cap`, `w_smax`); the weight is `Ob { w, k, d }` = w (I - k d d') in `points.rs` (unit test
  `points::lp_tests::whitening_2x2`); the intrinsics blocks take the 2 x 2 weight in `linearize.rs`, `slide.rs`,
  `hist.rs`; the four-lane observation model is bypassed while it is on. Frozen `out/jobs/lp_bin/m3` (+ 2 x 2 weights)
  and later. Scripts [lowlight/execution_study/lp_w0.py](reports/lowlight/execution_study/lp_w0.py), `lp_w1.py`, `lp_w2pre.py`.

### 21. Blur weights of the SLAM cameras (`NTBLUR*`) and the blur-relaxed threshold (`NTZB`)

- **Idea.** Down-weight an observation by its expected motion blur b = exposure x image speed (from the gyro, and the
  velocity for points with a known distance): sigma^2 = s0^2 + c b^2 / 12. Isotropic, or directional (larger along the
  predicted image motion, a 2 x 2 whitening). Separately, lower the correlation threshold of a tracked point with the
  expected blur (`NTZB`).
- **Test.** Residuals along / across the motion from the logs; full length on the night training pair (one or two
  samples); two dark test recordings by path error; against K (`nt_status.txt`, 17:40 and 19:00 blocks;
  [low_light_research.md](reports/low_light_research.md) 2.2, which read the score files the status file did not report).
- **Numbers.** Residuals of surviving night observations along / across the motion 0.21 -> 0.50 / 0.21 -> 0.31 px
  (b 0.3 -> 7.3 px): fitted c along 0.059, across 0.015, 17 times below the physical 1 (the correlation test keeps
  only the survivors); under the directional weights the along residuals grow (c 0.26-0.29): the measured c depends on
  the weighting. Official score (K 79.8 / 83.0 on 4_11, 81.1 / 89.0 on 4_10; mean of four K runs 83.2):

  | variant | 4_11 | 4_10 | mean |
  |---|---|---|---|
  | isotropic, fitted c (NTB, NTB2) | 88.3 / 86.5 | 82.1 / 81.4 | 84.6 |
  | isotropic + blur-relaxed threshold `NTZB=0.15` (NTBZ, one sample each) | 86.8 | 83.2 | |
  | directional, fitted c (NTD, NTD2) | 75.2 / 74.0 | 87.4 / 81.9 | 79.6 |
  | directional, physical c = 1 (NTDp, one sample each) | 84.4 | 89.1 | 86.8 (two runs) |

  Isotropic, dark test recordings (one sample): 4_3 0.52 m (K 0.46 / 0.38), 4_5 0.70 m (K 1.01 / 1.12). `NTZB`
  lowered the correlation losses by 10 %.
- **Verdict.** Nothing established: K's own two samples differ by 3.2 and 7.9 points; the isotropic weight and the
  blur-relaxed threshold gain on one recording and lose on the other; the directional fitted weight loses on 4_11 in
  both samples ([low_light_research.md](reports/low_light_research.md) 2.2 and 1 item 4). Four runs per variant is the least that
  says anything; NTBZ and NTDp have two. Not ported ([CONSOLIDATION.md](reports/CONSOLIDATION.md) 3).
- **Not tried.** Second samples of NTBZ and NTDp; a directional correlation test (not built); the weights on the day
  recordings.
- **Code (under the tag).** `srif/core_night/src/pls.rs`: `Pls::blur_factor`, `Pls::blur_fx` (the weight factor),
  the `NTBLUR` block of `Win::pls_new` (b from the rate at the stamp and the velocity; directional mode sets `Ob::k`,
  `Ob::d`), the switches read in `pls::setup` (`NTBLUR`, `NTBLURC`, `NTBLURM`, `NTBLURL`, `NTBLURS0`, `NTBLURS0C`,
  `NTBLURMODE`, `NTBLURX`, `NTBLURXC`); `Ob { k, d }` in `points.rs`. `NTZB`, `NTZBL`: `photo/mod.rs` (fields `zb`,
  `zb_l`) and `photo/track.rs` `View::obs` (the threshold `zmin`). Frozen `out/jobs/nt_bin/v2` (`NTBLUR`, `NTZB`), `v3`
  (+ `NTBLURMODE=2`). Patch scripts [lowlight/nightfix_study/nt_patch1.py](reports/lowlight/nightfix_study/nt_patch1.py) .. `nt_patch4.py`; residual script
  `nt_dirres.py`.

### 22. Blur weight of the RGB camera (`RGBBLUR`, `RGBBLURM`, `RGBBLURL`)

- **Idea.** The same isotropic weight for the RGB observations (model 1: s0^2 + b^2 / 12; model 2: s0^2 (1 + x (b /
  L)^2), L the patch width).
- **Numbers.** Night ([rgb_camera.md](reports/rgb_camera.md) 9.5): sequence_4_11 o 74.7, oB 84.2 / 73.5 = 78.8, baseline 81.4; 4_10 o 77.9,
  oB 79.6, baseline 85.0; path error 4_3 oB 0.43 against o 0.57 and K 0.46 / 0.38; 4_5 oB 0.73 against 0.92 and 1.01
  / 1.12. Better than plain RGB on all four night recordings, at the baseline only on the two test recordings. By day
  neutral (90.8 / 75.3 / 97.0 / 81.8 against 91.5 / 77.9 / 96.1 / 85.2). Turn test 0.080 (paired -0.015 +- 0.009).
  Under model 1 the blurred observations are no longer fitted (residual 1.22 px at 9.9 px blur), so model 1 is an
  upper bound (9.3).
- **Verdict.** Not for adoption as it is (isotropic, provisional); RGB is switched off at night by `RGBTEMAX` instead.
  Not ported ([CONSOLIDATION.md](reports/CONSOLIDATION.md) step 2).
- **Not tried.** The directional (2 x 2) form the user asked for; full-length runs of model 2 (implemented and
  bit-checked, runs dropped).
- **Code (under the tag).** `srif/core_rgb/src/photo/track.rs` `View::rgb_wt`; parameters in `photo/mod.rs`
  (`rgb_blur_m`, `rgb_blur_l`); `RGBDIAG` (ported) in `rsc.rs` (`Brk::rs_count`, `rs_done`). Binaries `rg_bin/v11`
  (`RGBBLUR`), `v13` (`RGBBLURM`, `RGBBLURL`).

### 23. Night matching variants (`NTZN`, `NTZDROP`, `NTMED`, 7 x 7 patches, larger pyramid level, `NTZLOG`)

- **Idea.** At night 61 % of photometric point losses are alignments rejected by the correlation test (threshold
  0.75), point life 3 frames against 11 by day ([low_light.md](reports/low_light.md) 5.3). Keep more of them: a threshold from the noise
  model (`NTZN`), drop the worst pixels of the 5 x 5 comparison (`NTZDROP`), a 3 x 3 median of the image (`NTMED`),
  larger patches (`PHR=3`, 7 x 7).
- **Diagnosis first** (`NTZLOG`, 4_11 first 3000 frames, 350 k alignments; `nt_status.txt` 19:00): 24.9 % lost; lost
  patches have template contrast median 9.8 against 24.9 for those that pass; below 2 x the noise a correct match
  cannot reach 0.75 by noise alone (52 % of the losses); dropping 1 / 2 worst pixels rescues 15 / 25 %, the
  noise-aware threshold 46 % (counts, not accuracy). Image noise at gain 15, 14 ms: about 5 in the front end's
  square-root units; speckles in about 1 % of patches (script [lowlight/nightfix_study/nt_noise.py](reports/lowlight/nightfix_study/nt_noise.py)).
- **Numbers.** First 3000 frames (300 s) of 4_11, `nt_bin/v4`, one sample each ([low_light_research.md](reports/low_light_research.md) 2.2):

  | setup | tracked / frame | correlation losses to frame 2800 | gated | error 5 s | ATE |
  |---|---:|---:|---:|---:|---:|
  | default (NTz0) | 337 | 344 047 | 13.9 % | 0.092 m | 0.207 m |
  | noise-aware threshold `NTZN=0.2` | 220 | 343 544 | 17.1 % | 352 m | diverged |
  | 2 worst pixels dropped `NTZDROP=2` | 355 | 277 295 | 15.3 % | 0.095 m | 0.223 m |
  | 3 x 3 median `NTMED=1` | 423 | 59 051 | 17.9 % | 0.086 m | 0.210 m |
  | 7 x 7 patch `PHR=3` | 339 | 349 750 | 11.9 % | 0.093 m | 0.195 m |

  Full length, median filter (NTM, NTM2): sequence_4_11 71.9 / 73.6 against K's 79.8 / 83.0; 4_10 trajectories on
  disk, not scored. Earlier, a lower threshold 0.65 at high gain (`EXZ`, [exposure.md](reports/exposure.md) 4(f)): -4 points, two samples.
- **Verdict.** No go for these configurations: keeping more short tracks did not help in any measured form. The median
  filter, the cleanest test of "more tracks" (-83 % correlation losses, +29 % points tracked), lost 9 points; why is
  not determined (candidates in [low_light_research.md](reports/low_light_research.md) 2.2). `NTZN=0.2` diverged within 20 s, during the start
  phase; whether from the admitted matches or a defect of the switch is not determined. `PHR=3` did not reduce the
  losses (the correlation depends on contrast / noise per pixel, not on the pixel count). Not ported.
- **Larger pyramid level.** Not tried: the run lists `out/jobs/nt/*.list` have no `PHLEV`, and
  [low_light_research.md](reports/low_light_research.md) 1 item 6 proposes "alignment and test on pyramid level 1" as untested ("try only together
  with item 3", the information weights).
- **Not tried.** Alignment on pyramid level 1 at high gain; the noise-aware admission with honest weights (W2, item
  20); `NTZDROP` and `PHR=3` at full length.
- **Code (under the tag).** `srif/core_night/src/photo/night.rs` (whole file: `opts`, `judge` = the correlation test
  with `NTZN` / `NTZDROP` / `NTZLOG`, `zncc_drop`, `median3`, `gain_ns`, `gain_s`, `done`; gate `NTZG`, default gain
  8, so nothing acts by day); called from `photo/track.rs` `View::obs` (`judge`) and `load_pyr` (`median3`), and
  `main.rs` (`night::done`). `PHR` and `PHLEV` are switches of `srif/core` (`photo/mod.rs`) and stay. Frozen
  `out/jobs/nt_bin/v4`; run lists `out/jobs/nt/lZ0.list`, `lZ1.list`, `lM.list`.

### 24. References chosen by blur (plan step B1)

- (a) No new points in smeared frames: templates older than 3 frames are lost at the same rate (3.9-4.7 %) whatever
  the blur of their frame of creation; (b) keyrigs by blur: keyrigs from frames above 4 px re-acquire 0.97-1.00 points
  per point held against 1.04-1.40, and the thinning already removes them within about 7 frames; (c) a frame below
  1.5 px comes within 1 s for 87-92 % of night images, used in the oracle's schedule. No go for (a) and (b); nothing
  built ([low_light_execution.md](reports/low_light_execution.md) B1, `lp_status.txt`). Scripts `lp_b1.py`, `lp_b1k.py`.

### 25. Exposure and gain metadata in the front end (`EXGAIN`, `EXSAT`, `EXZ`)

- **Numbers** (against the reference configuration, [exposure.md](reports/exposure.md) 1): exposure steps account for at most about 2 % of
  the front end's losses. Gain fixed to the metadata loses 12 % more points; a band around the metadata diverges on
  sequence_2_11 at the start in both samples; no gain at all loses 17 % more points. Saturated templates excluded
  (`EXSAT`): benchmark -1.4 points, two turn-test clips run away, TUM-VI room1 / corridor1 ATE +13 % / +24 %. Gain-
  dependent threshold (`EXZ`): -4 points.
- **Verdict.** Rejected. Kept: the exposure data files (`expo.csv`) and the exposure-based start time
  (`tools/expo_t0.py`; [parked.md](parked.md) B). Code: copy `srif/core_expo` (removed 2026-11-24, commit 93273ed; git history),
  switches and changes listed in [exposure.md](reports/exposure.md) 5, 6.

### 26. Corrected accelerometer time offsets (`ta` pinned)

- The factory accelerometer offsets are off against the gyroscope by a device-specific amount (-0.37 ms on A, +0.18
  ms on B) ([exposure.md](reports/exposure.md) 15.1). In the estimator as a pinned `ta`: turn test 0.195 against 0.184; the four night
  clips worse (+0.055 +- 0.017 deg); full length mean 71.6 against 71.8 / 72.6; one fragile rate-test clip lost
  ([exposure.md](reports/exposure.md) 15.4, against the previous default). Not added; the offsets are a finding for a batch adjuster
  (VI-BA table in [exposure.md](reports/exposure.md) 15.1).

### 27. Other start procedures and the health check

- Against 35 runaway starts of the reference: wide velocity prior with more iterations 13 still run away; stillness
  test 28; velocity from first-frame stereo points 28; front end later (`PHSTART=2`) 5 of 35, as corners alone; a
  later first frame is no cure for a start in motion ([startup.md](reports/startup.md) 7). Health check with restart (`RESTART=2
  HCREJ=6`): 7 restarts in 191 starts, one saved, one good start lost; no setting saves more than it costs; not tried
  with the grace time. None kept. Code: copy `srif/core_init` (removed 2026-11-24, commit 93273ed; git history);
  switch table [startup.md](reports/startup.md) 8.

### 28. Inertial integration variants (`srif/core_imu`)

- **Verdict** ([imu_integration.md](reports/imu_integration.md) 1): the integration is good enough; the gyroscope calibration is not (scale
  0.1-0.3 % off, following temperature: taken up by items 3 and 16). Tried without gain against the reference
  configuration: tighter bias walks (k +0.68 against +0.63 +- 0.17, rotation error over 5 s -5.5 %, one sample),
  regularized stamps (none shown), `td` / `ta` states (none on the turn term), the Earth's vertical rate (`EARTHRATE`,
  none), the scale error modelled as noise (worse: turn test 0.598 against 0.506). The second IMU was used only as a
  check. Code: copy `srif/core_imu` (removed 2026-11-24; git history), switches in [imu_integration.md](reports/imu_integration.md) 6.

### 29. The calibration used other ways (`CALPIN`, tight law priors, `BGMEAN`)

- The thermal law as a feed-forward without states: worse on the turn test than the plain states (these: 0.236 behind
  a hold, 0.198 once the information is let in slowly; reference 0.505), and in the benchmark below the states on the
  four recordings where both ran. "State = deviation from the law with the law's scatter as
  prior" does not work as designed: the filter moves a released state by 2.4-4.8 prior sigmas in one frame, so the
  tight prior does nothing or holds the state at the law's error. A
  constant per device is as bad as the factory values across seasons ([calibration_thermal.md](reports/calibration_thermal.md) 1.2, 1.3). The
  switches are in `srif/core` (`calx.rs`, `io.rs`), off.

### 30. Exposure-dependent image time (uniform shift)

- Frame times moved by the measured exposure dependence made the turn test worse (0.530 against 0.506); moved the other
  way better (0.439) but two clips ran away and sequence_2_11 diverged ([exposure.md](reports/exposure.md) 1.5). The later explanation: a
  uniform shift is not rectified; only the slope of the delay along the rows turns the heading ([steady_rate.md](reports/steady_rate.md) 5.3),
  which is what item 4 models. Not kept; tools `tools/expo_retime.py`, tracks `exT`.

---

## Parked or not finished

### 31. Steady heading rate: the remaining baseline

- **What is known.** The sunlit negative part was the row skew at short exposure, removed by item 4. The Earth's
  rotation is not the rate (item 5). The old default's night rate (+0.14 / +0.17 deg/min) is gone with the keyrigs
  (item 6). What is left once the row delay is removed: a positive baseline, the same in every class
  ([steady_rate.md](reports/steady_rate.md) 1.5, 1.6); it is not a slow gyroscope-side rate fixed in the world or the body
  ([earth_rotation.md](reports/earth_rotation.md) 1.7); the bias walk does not move it ([steady_rate.md](reports/steady_rate.md) 5.3).
- **Expected value.** What-if on stored runs: the baseline out too would raise the sunlit recordings and the mean of
  eleven clearly ([steady_rate.md](reports/steady_rate.md) 6.3; a what-if, not a run).
- **State.** Cause not determined; last touched by the set 3 diagnosis (item 32: remaining
  +0.02 to +0.04 deg/min of glasses A; warm glasses-B recordings +0.093 against +0.015 for cold ones). [parked.md](parked.md) B.

### 32. Set 3 diagnosis: which calibration states to estimate, per recording

- What remains against the old focal configuration on the long recordings is the heading rate only; one glasses-B
  recording (sequence_3_8) keeps a clearly larger rate, cause not determined. Stopped by the user on 2026-11-26 until the filter has consider (Schmidt) states that can switch the calibration of specific
  parameters on and off online ([parked.md](parked.md) B).

### 33. Steps of the low-light plan not started

- The matcher thread (step 2: resident LoMa process, client thread), the oracle's delay arm (`MRDELAY`), W2 and W3
  (noise test, admission), B3 (residual blur term), the oracle on the dark test set ([low_light_execution.md](reports/low_light_execution.md), "Not
  done"). All gated out by the results of items 10, 12 and 20. Plan in [low_light_plan.md](reports/low_light_plan.md).

### 34. Lifted points, single precision, GPU paths

- Lifted points (`LIFT`, `LROW`, `LBACK`): functional, under regression tests; help only one-camera LaMAria with our own
  front end, worse on TUM-VI outdoors, 2.3x time ([parked.md](parked.md) A). Single precision (feature `f32`): GPU mixed precision
  8.4 ms per frame with accuracy close to f64; pure CPU f32 poor (R_04 1.49 %) ([parked.md](parked.md) A). The GPU paths refuse
  the keyrigs, the parasitic-light model and timed cameras, and know neither the 2 x 2 weights nor the matcher points
  ([reacquisition.md](reports/reacquisition.md) 7, [consolidation.md](reports/consolidation.md), [general_rig.md](reports/general_rig.md) 1.6, item 12).

### 35. Smaller parked items

- Kept in [parked.md](parked.md) with their state: the second IMU, the magnetometer and barometer, principal point and distortion
  as states, accelerometer matrix and g-sensitivity, camera-IMU time offset, filter over-confidence, exposure-based
  start for starts at rest, iterations per solve on TUM-VI outdoors, the frame-deformation extrinsics prior, the
  thermometer-free thermal mean, a simplified parasitic-light model for low brightness, fewer keyrigs, moving-platform
  recordings, indoor / outdoor transitions, and the loose ends of its section C.

---

## Studies that changed no code

### 36. Drift analysis of the long recordings ([drift_analysis.md](reports/drift_analysis.md), 2026-11-23)

- The error is a heading error (heading taken from the pseudo ground truth: scores 47.6 / 52.0 / 56.1 -> 83.1 / 80.0 /
  88.5 on sequence_2_11 / 4_11 / R_12_10cp), 3-5 deg in 17-20 minutes, made in a few short turns, proportional to the
  signed rotation with the sign of the device. Set the direction for items 3, 4 and 6.

### 37. Heading drift in turns and the turn test ([yaw_drift.md](reports/yaw_drift.md), 2026-11-24)

- The drift follows the net rotation; the turn term is calibration that moves with temperature (batch calibration
  applied: turn test 0.438 -> 0.194 on the 24 clips that have one). Estimator variants that did not help the turn test (reference configuration):
  current Jacobians instead of first-estimate ones (0.502), inertial rows projected off the heading (0.506), three
  iterations (0.503), sixty latents (0.495); worse: no latents 0.616, no stereo share 0.622, one camera 0.530, 20 Hz
  tracks 0.535, corner tracks only 0.634, more weight on the images 0.57 ([yaw_drift.md](reports/yaw_drift.md) 1.4).

### 38. Low light: set 4 ([low_light.md](reports/low_light.md), [set4_scores.md](reports/set4_scores.md), 2026-11-26)

- Training recordings: today's default 85.0 / 81.4 (4_10 / 4_11), previous default 55.5 / 55.7, SLAM Dunk batch 90.6 /
  93.6. Test recordings, path error against SLAM Dunk batch: 0.54 m against 0.73 m (mean over the 8 recordings where
  they ran; 4_2 diverged with both defaults; item 13). Night limits: point losses to the correlation test, observations weighted alike whatever the blur. The RGB
  camera is no help at night (neither brighter nor sharper, [low_light.md](reports/low_light.md) 5.9). This study started items 10-13 and
  20-24.

### 39. Initialization survey ([init_survey.md](reports/init_survey.md), 2026-11-23)

- How SLAM Dunk's VIO, DM-VIO and others start; kept for reference; input to item 1.

### 40. UZH-FPV: a racing drone ([uzhfpv.md](reports/uzhfpv.md), 2026-12-02)

- **Idea.** Run the estimator on the UZH-FPV dataset (Snapdragon Flight: stereo fisheye 640 x 480 at 30 Hz, IMU at
  500 Hz, 5 to 12 m/s; cameras forward or 45 degrees down; outdoor and indoor) and measure it the way the dataset's
  leader board does.
- **What it needed.** The sensor's inertial noise in place of the dataset's Kalibr file (30 and 250 times too
  large: biases and camera rotations wandered); a stereo self-calibration in the tracker (`--xcal`: the forward
  rig's second camera is 6 mrad from Kalibr's chain, the epipolar gate refused nine cross-camera matches in ten);
  masks of the drone's frame for both front ends (`srif-track mask`, `--mask`, `PHMASK`); stiff biases. From the
  indoor flights: the cameras' principal points as states (`CAL=..i0i1 CALINT=2,3`: they are 1 to 2.5 px from
  Kalibr's on the 45 degree rig and on the outdoor forward rig; fixed, the estimate turned 0.3 to 0.5 % too far), a
  walk of its own for the accelerometer's vertical bias (`BAWZ`, new: that bias falls by up to 0.3 m/s2 in the
  seconds after a take-off), and the score taken with the stamps of the images, which is the clock of the ground
  truth (`tools/uzhfpv_submit.awk`).
- **Numbers.** The sixteen sequences with public ground truth: 0.448 % translation, 0.0154 deg/m rotation (relative
  error over 40 to 120 m; `srif-eval fpv`, the same numbers as rpg_trajectory_evaluation); outdoor four 0.425 % /
  0.0101, indoor forward six 0.535 % / 0.0195, indoor 45 six 0.376 % / 0.0158. With the settings of the outdoor work
  alone: 0.534 % / 0.0201 (indoor 45: 0.588 % / 0.0312). The leader board's best over its own six sequences:
  0.375 % / 0.017 and 0.457 % / 0.018. outdoor_forward_1 as distributed: 1.37 %.
- **Verdict.** In `srif/`: `get_uzhfpv.sh`, `eval_uzhfpv.sh`, `profiles/uzhfpv.env`, default on UZH-FPV sequences.
  TUM-VI is unchanged (tracks file and trajectory of room1 the same bytes).
- **Not helped.** All the intrinsics as states (better on the 45 degree rigs, worse on the forward rigs: 0.522 % /
  0.0235 against 0.429 % / 0.0139 on five forward flights), the focal lengths alone, time offset, gyroscope and
  accelerometer matrices as states; historical keyrigs; looser bias walks; one camera.
- **Open.** The indoor forward rig gains nothing from the two indoor settings and loses a little (0.504 % to
  0.535 %); its yaw error is the largest left, and its gyroscope reads 0.24 to 0.47 % high about the vertical. The
  45 degree rig's estimate still turns 0.5 to 1.8 mrad/s too fast. A vertical bias walk that is loose only after
  the take-off was not built. No official number: the leader board's sequences have no public ground truth.

### 41. UZH-FPV: the preparation of the tracks made causal ([uzhfpv.md](reports/uzhfpv.md) section 6, 2026-12-03)

- **Idea.** The estimator of entry 40 is causal, its input was not: the stereo self-calibration (`--xcal`), the
  masks, the first frame (quietest second of four) and the last (the landing) were found from the whole recording.
  Do each from what has been seen up to the frame at hand.
- **What it is.** `srif-track klt --xcal-live`: the tracks file keeps Kalibr's stereo chain (the estimator's own
  rotation states do the rest) and the cross-camera gate follows a fit of the matches seen so far: rows only from
  frames with image motion, the last 2000 of them, Tukey's weight from the calibration, a fit accepted when 80 % of
  its rows within 4 px are within 1.5 px, the gate at the median of the accepted fits. `srif-track mask --live`:
  the masks of the images so far, as a list with times that tracker and estimator (`PHMASK`) follow. First frame
  1.2 s after the first image, last frame the end of the recording. One switch, `CAUSAL` (tried as `CAUSAL=1`).
- **Numbers.** Sixteen sequences: 0.445 % / 0.0154 deg/m against 0.448 % / 0.0154 (outdoor 0.434 / 0.0101 against
  0.425 / 0.0101, indoor forward 0.524 / 0.0189 against 0.535 / 0.0195, indoor 45 0.373 / 0.0164 against 0.376 /
  0.0158). The live rotation ends within 0.5 mrad of the whole-recording fit about the baseline and 1.5 mrad about
  the other axes; the first mask comes 4 to 35 s before the take-off. Tracks and poses of a run that stops at the
  landing are the first bytes, and the same digits, of the run that goes on.
- **Verdict.** The default of the UZH-FPV scripts since 2026-12-03 (`CAUSAL=0`: the preparation from the whole
  recording; `XLIVE`, `MASK`, `T0`, `END` one by one).
- **Not helped.** A start value for the rotation from the second at rest before the first frame (12 mrad wrong
  about the weak axes on outdoor_forward_1, 0.470 % against 0.425 %; about the baseline alone -19 mrad on
  indoor_45_9 where it is -4.4). Every match of every frame in one set of normal equations with Huber's weight:
  the frames at rest and the false matches of the walk to the start hold the fit 20 to 150 mrad off (outdoor_45_1:
  45 % of the matches within the gate against 88 %), although the sixteen still scored 0.448 % / 0.0151. Huber
  over an even sample of the rows of frames with motion: follows the false matches of the walk (indoor_45_9: -25
  -50 18 mrad), slow to come back. The last accepted fit instead of the median: the weak axes wander between -3
  and 34 mrad on indoor_45_2.

---

## December 2026: baselines n.2 to n.5, the batch comparison

Compiled 2026-12-13. Only training scores are quoted.

### 40. Consolidation of 2026-12-05 (baseline n.2)

- **What.** The profile takes the linear cross-blur (`PHXBLUR=3 PHXBK=1`, dropped where a recording has no exposures;
  item 10), drops the elevation sky rule (`SKYEL=-100`) and takes the label-map rule in its place (`SEMKILL=1,2,3,6`:
  people, animals, water; the inside of the sky dropped, its edge far-only: `SEMSKYRHO`, `SEMSKYAGE`, `SEMSKYIN`). The
  maps arrive late: `SEMDELAY=<n>` applies a map n frames per image after its frame (scored runs: maps computed once,
  coarse 8 px cells, 0.27 s per image, `SEMDELAY=3`; user's rule: never the asynchronous live mode); `SEMLIVE=<command>`
  computes them in a worker thread during the run (`srif/tools/sem_server.py`; deterministic with `SEMDELAY`).
- **Result (training eleven, two samples).** Previous profile 81.9; elevation rule off alone 84.3; consolidated
  (coarse maps with delay) 83.8; the same without maps 84.0; fine maps without delay 83.7. The coarse delayed maps
  equal the fine ones (nothing lost by the live form); the label-map rule moves recordings (R_12_10cp +6.7,
  sequence_2_11 -5.2, sequence_4_10 -4.7) but not the mean; all of the gain is the elevation rule off.
- **Defect found on the whole dataset and fixed (2026-12-06).** Without a label map the consolidated profile had no
  sky rule at all: runs under an open sky diverged or turned. The profile now keeps the elevation rule where a run has
  no label map (`RP_NEEDS_SEM=SKYEL` in `run_profile.sh`). A first label map applied before the visual-inertial
  alignment can spoil a start: `SEMSTART=20` (the rule acts only 20 frames after the filter has started).
- **Parked:** short retry, corner candidates, sharp keyframes as matcher rigs ([parked.md](parked.md) B4).

### 41. Starts, divergence and lost tracking (baselines n.3 and n.5)

- **Restart machinery** (`restart.rs`, 2026-12-05): `DIVV=<m/s>` ends a segment at its last healthy frame on a speed
  above the limit or a non-finite state, removes the poses after it and restarts; `VIASN=<s>` retries a start until
  it holds; the `.seg` file lists the segments. The restart keeps a trajectory finite but does not rescue the score
  of a run whose cause stays (a sky rule missing). `DIVV` stays off: a vehicle can go fast.
- **What separates a failure** (about 400 stored runs, `HEALTHLOG`): not the size or change of the biases, not the
  agreement with an inertial prediction (a runaway is inertially consistent). The residuals separate while the
  failure develops (corner tracks' median whitened residual 0.9-1.5 healthy, 5-37 failing; gated share 7-18 % against
  40-63 %), but a wrong state becomes self-consistent again later. The cleanest signal: the number of points kept in
  the newest frame, tracked at least 1 s and nearer than 100 m (n_fin): healthy runs 130-460, a runaway 0-10 within
  2 s and 0 for good, wrong starts 7-10 and then 0.
- **`TRKLOST=<share>`** (gated share of the corner tracks over 5 s) built, then **`TRKPTS=10`** (n_fin below 10 for
  3 s; `TRKPTSWIN`, `TRKPTSOK`, `TRKPTSLOOK`): within the start window the start is discarded and retried, later the
  segment ends where the low stretch began, minus `TRKBACK`, and the run restarts. Replayed on the 74 healthy
  runs of sets 1-4 it never fires (smallest 3 s window-maximum of n_fin 14, night recordings). In the profile since
  n.3 with `SEMSTART=20`, `VIASN=10`.
- **`BAJUMP=0.12`** (n.5, 2026-12-09): a segment also ends when the accelerometer bias leaves its recent median by
  more than 0.12 m/s2 (from 60 s into a segment; the last healthy line is where the jump was below 0.05, minus 1 s).
  Over 2.26 M frames of all recordings the statistic's 99.9th percentile is 0.041-0.047; it fires once, where a
  vehicle's acceleration went into the bias of an RGB run while the interior was still tracked. `srif bajump`
  applies it to a stored trajectory. The same statistic on the gyroscope bias is no use.
- **Start delay:** most recordings start 1 s in, all within 4.5 s but one start retried (10.4 s).

### 42. Smoothed trajectories (baseline n.4)

- **What.** Before a frame leaves, the filter writes the conditional of that frame given what remains (`RTS=<file>`,
  `rts.rs`); `srif smooth` runs the backward pass from the last frame (`smooth.rs`), jointly with the calibration
  states (2026-12-09: one mode only, the calibration recovered from the records and carried unchanged through the
  start phase; the `.cal` table holds the instantaneous and the smoothed value of every calibration state). Runs of
  several segments keep every segment's records and cut each backward pass at the segment's last kept frame.
- **Result.** Training eleven (n.3): +0.7 without RGB (never lower, largest +1.9), +0.4 with it. The score is set
  by the slow drift, which the backward pass does not remove; its gain is local (velocity, attitude, the starts).
  Elsewhere no score gain. Smoothing with or without the calibration recovered: not distinguishable.
- **Caveat (2026-12-12).** The records are taken from the filter's last solve, after its elimination approximations
  (`POL`, latents): the smoothed state is the RTS of the filter's chain, not the minimizer of all rows the filter
  entered (item 46).

### 43. The bridge across tracking losses (`srif bridge`, baselines n.4 and n.5)

- **What** (user's design, 2026-12-06 / 08). Where tracking is lost (inside a vehicle) the gap between two
  segments [a, b] and [c, d] is crossed by the one IMU alone, with the filter's own inertial model and settings,
  conditioned exactly at b (state) and at c (body velocity, gravity direction, biases: 11 conditions); the restart's
  position and heading are the 4 unknowns. Iterated Kalman smoother with one noise-free terminal measurement;
  calibration interpolated over the gap (`BRGCAL`). The `.brg` file gives per bridge the chi2 of the end conditions
  and the 4 x 4 covariance of the placement. `srif/bridge.sh`, `srif/core/src/bridge.rs`.
- **Choices measured** (against GPS fixes on both sides of a gap):
  conditioning point c 15 s into the new segment (`BRGCDELAY`; earlier is unsettled, later lengthens the inertial
  stretch); calibration interpolated and iterated (both needed on the longest gap); segments shorter than 120 s
  between two losses left out (keeping them is wrong everywhere; chi2 says so); the biases of the lines at b and c,
  not settled values from later (they belong with that line's velocity and tilt). The result is off by metres, against
  tens of metres for a splice that holds the position.
- **n.5 additions** (2026-12-09): the barometric height change as one more noisy row (`BRGBARO`, `srif-vrs
  dump-baro`; also an independent test of a bridge: a failed one was 19 sd off); a short first segment left out
  (`BRGDROPLEAD`, 60 s); an inconsistent bridge (chi2 above `BRGCHI2` 400) retried from 3 s further back
  (`BRGRETRY`). The variants of a good long bridge scatter by 5-30 m under 3 s shifts: that is its own stated
  uncertainty, no test removes it.
- **Optional, not in n.5:** a relative 4-dof prior from sparse GPS on both sides of a gap (`BRGGPS`, 500 m / 900 s
  windows, sigmas inflated x 2.5, Huber), its disagreement as a third test; the gyroscope biases of the ends as
  estimates only together with it (`BRGBGSD`; alone it is harmful). `<out>.cond` keeps the data a bridge is
  conditioned on, so a batch can set up the same problem.

### 44. The RGB camera on n.3 to n.5

- Training eleven, n.3 (one sample): 83.9 / 84.6 without RGB (instantaneous / smoothed), 88.3 / 88.7 with it. Lower
  with RGB on sequence_4_10 (-5.3) and sequence_1_19 (-3.6), level on 2_12 and 3_18. Most of RGB's gain is a shift
  of the heading rate (counter-clockwise without RGB on most recordings, -0.02 to -0.08 deg/min with it), which
  overshoots on some recordings. With RGB, about 60-90 ms per frame become 140-200 on the shared machine.

### 45. Logs and tools for a batch version of the filter (2026-12-10 to 12-12)

- For VI-BA, extended to a batch adjustment with exactly the filter's model: `OBSLOG` (every
  observation, re-indexed to the trajectory's lines by `out/full/vibaobs.py`), `OBSLOGFULL=1` (full precision; the
  4-decimal log was not the cause of anything), `OBSUSE=<file>` (the fate of every observation: linearized into the
  block, gated at linearization, behind the camera, still raw at the end; 94-98 % linearized by day, about 70 % at
  night, where the rest are points dying within 2 frames). Writing the logs changes nothing (checked trajectory- and
  log-identical on all 23 training recordings).
- `srif evalmodel` evaluates the filter's own cost terms at a stored state. It found the second inertial path
  (`PREINT=1`, off by default) 5 % short of noise: fixed, now within 0.1 % of the default path.
- Ingestion logs: `INGLOG` (text), `INGLOG6` (binary, every frozen visual row in full with its Jacobians, lin and
  current values; reader `out/full/chk6.py`), `INGLOG8` (`inglog8.rs`: inertial rows, calibration steps, the start
  snapshot, eliminations with their coupled points; reader `chk8.py`).

### 46. The filter against a batch on the same model (2026-12-12 / 13)

- **Question.** The batch on the filter's own model and observations, started at the filter's smoothed state, moves
  the heading: about -0.7 deg/h by day (six of seven day recordings) and +1.2 at night.
- **Ruled out.** The frozen rows: carried to the smoothed state, the frozen visual rows equal the nonlinear residuals
  there to 0.12 sigma rms and pull the heading as the batch's rows do (0.01-0.03 deg/h per class); the inertial rows
  agree to 0.0003 deg/h. So the linearization of the rows is not the difference.
- **Variants** (R_12_10cp / R_11_5cp, smoothed score; heading in deg/h against the batch; n.5 G: 93.4 / 99.8,
  heading -0.27 / -0.55, batch -1.28 / -1.26):
  - raw window `NR` (frames a row stays raw and relinearized before it is frozen; default 5): R_11 heading -1.17 /
    -0.55 / -1.46 / -0.04 / -0.32 for NR = 3 / 5 / 10 / 20 / 50 (scores 99.6 / 99.8 / 98.5 / 99.6 / 98.7): no trend,
    the batch inside the range; R_12 NR = 50: 91.2, heading +0.95, away from the batch; NR = 50 costs about 310 ms
    per frame;
  - current-estimate Jacobians (`FEJ=0 RELIN=2`): R_12 73.7: inconsistent;
  - elimination rule `POL` (how a frame's pose is eliminated while live points hold rows on it): 1 and 2
    (over-confident) 92.5 / 93.1 on R_12, 4 (weights by coupling squared, closer to exact, conservative) 94.7;
  - latents `LAT`: 60 -> 93.7, 120 -> 94.5 on R_12;
  - `POL=4 LAT=120` together (about 2.5 times the time per frame): R_12 95.5, R_11 99.9, sequence_1_19 95.4
    (93.8), sequence_4_11 80.9 (81.5), sequence_4_10 83.1 (83.1): day recordings gain, night ones do not, and the
    night headings move away from the survey.
- **Verdict.** None of `NR`, `POL`, `LAT` moves the filter's heading towards the batch's. One filter run varies by
  about 0.9 deg/h in heading and 2 points in score (sequence_4_11 with the parasitic-light model off: -2.16 against
  -1.29 deg/h, where the model does almost nothing). The shift stays unexplained ([parked.md](parked.md) C). An
  exact elimination does not exist in the code (about a day of work; [parked.md](parked.md) N).

### 47. Parasitic-light variants (2026-12-12 / 13)

- R_12_10cp, smoothed score / heading (deg/h): n.5 93.4 / -0.27; model off (`PLS=0`) 88.2 / +1.86; SLAM Dunk's set
  (eps 1/100, t0 0, no smear attenuation) 94.5 / -0.66; eps 1/89 and t0 0.35 ms without attenuation 89.4; eps 1/89
  and t0 0 without attenuation 89.5. sequence_4_11 with the model off: 79.4 (n.5 81.5).
- Read: the model is worth about 5 points and 2.1 deg/h on R_12; without attenuation t0 does not move the score; the
  5 points between eps 1/89 and 1/100 are within one run's noise. The batch on identical observations prefers
  today's values with attenuation (SLAM Dunk's set 88.6 / -1.58 against 89.2 / -1.28; 2 % higher visual cost).
- How the filter applies the shift: evaluated again at the current estimates (frame pose, velocity, biases through
  the integrated inertial table, the point's inverse depth) before every solve and slide while the row is raw;
  frozen with the row; its derivatives are not in the Jacobian.
- Photometric smear length: on R_11 the photometric row slope crosses zero at 1.11 px on both grey cameras (cost
  lowest at 1.0-1.2) against the 0.8 in use; not run in the filter ([parked.md](parked.md) N). Next: the parameters
  fitted against control points on sequence_5_11 by the batch, then tested in the filter.

### 48. Longer tracks from SLAM Dunk's SIFT stage, as batch input (2026-12-10 / 12)

- SLAM Dunk's own SIFT stage, unmodified, run on the filter's key rigs and causal poses (causal by construction;
  about 2 minutes per 30-minute recording on 8 threads) gives tracks at least as long as SLAM Dunk's (median span
  4.0 s against the filter's 1.0 s). In the batch: SIFT alone is the best input by day (sequence_2_12 67.6,
  sequence_3_17 82.1, sequence_2_11 95.3, against 51.1 / 68.7 / 89.9 on the filter's observations), adding the
  filter's observations costs 7-13 points, and at night SIFT alone loses 9 points (sequence_4_11). Inputs exist for
  all recordings; stopped by the user until the batch's own gap to SLAM Dunk's batch is understood
  ([parked.md](parked.md) N). Not built into the filter.
- 2026-12-16, the stored tracks added to the batch that keeps the filter's model and observations (ordinary
  landmarks, direct solve). At the 1 pixel weight rule the SIFT rows carry a tenth of the weight their residuals
  earn (0.44-0.66 px rms, no bias); at the earned weight: nothing on recordings without a revisit (sequence_5_11
  82.9 against 82.0, sequence_1_19 97.1 against 97.6), and sequence_2_11 87.6 to 97.9 (heading rate -1.69 to -0.32
  deg/h). With the tracks cut at 2 minutes sequence_2_11 gives 90.3: the gain is the 745 tracks of one revisit
  (places seen at 567-633 s and again at 744-820 s), not track length. The training paths are open: a usable loop
  on three of thirteen recordings.
- What a loop is good for as a reference: one number, the heading between the two visits, pinned by the ties to
  about 0.01 deg (outside the loop the tied batch is no reference). On sequence_2_11 the batch, the smoothed filter
  and the causal filter all miss it by the same 0.2 deg (4 deg/h over those 3 minutes): an error of the
  measurements or their model, not of the estimator. The exposure-dependent displacement of item 50 takes out 63 %
  of it in the batch, with the static decentering 77 %, twice the displacement overshoots: a confirmation of those
  two corrections that uses no control point. The filter keeps half of the miss with the same corrections.

### 49. The RGB camera at night, selected by predicted blur (2026-12-14; tentative, on n.5)

- **Question.** At night the RGB camera goes unused (14 ms exposures against `RGBTEMAX=10`). Can a limited use,
  selected by the predicted motion blur and not by the exposure time, help?
- **Measured.** Rotation over the exposure is 9-10 mrad at the median; the best 20 % of the images are below
  5.0-5.3 mrad (1.5-1.6 px at the half-size image), and they come in bursts (gaps of 0.9-1.0 s at the 90 % point,
  up to 24-31 s). Translation is as large: a point abeam at 5 m moves 3 mrad at walking speed.
- **Built** (off by default, bit-identical when off): `RGBBLURF=<px>`, a gate per image on the rotational smear;
  `RGBBLURP=<px>`, a gate per point on the motion of its projection over the exposure of its row (rotation,
  velocity, the point's current distance); `RGBBLURLOG`.
- **Runs.** Two night training recordings, four rounding samples per arm, with `RGBTEMAX=15`; smoothed score,
  sequence_4_10 / sequence_4_11, and the difference to n.5 over the 8 pairs:

  | Arm | 4_10 | 4_11 | Difference |
  |---|---|---|---|
  | n.5 (no RGB image at night) | 86.5 | 80.7 | |
  | every image | 83.3 | 85.8 | +1.0 +- 1.8 |
  | frame gate 1.6 px (19-22 % of the images) | 88.3 | 82.6 | +1.9 +- 1.0 |
  | point gate 1.5 px (27-29 % of the alignments) | 88.5 | 85.5 | +3.4 +- 0.8 |
  | frame gate 1.6 px + point gate 1.0 px | 86.8 | 84.2 | +1.9 +- 1.5 |

- **Verdict so far.** The point gate is resolved from n.5 (ahead in all 8 pairs; causal +2.9 +- 1.0) and spreads
  least between samples; every image gains on one recording what it loses on the other; the frame gate and the
  combination are positive but not resolved, and the three gated arms are not separated from each other.
- **Dose response of the point gate** (same samples): 1.0 px +2.1 +- 0.7, 1.5 px +3.4 +- 0.8, 2.5 px +3.3 +- 1.2,
  no gate +1.0 +- 1.8: a flat top between 1.5 and 2.5 px, the spread between samples growing with the threshold.
- **Preliminary n.6**: n.5 with `RGBTEMAX=15 RGBBLURP=1.5`, run on the low-light set only.
  On one of its eleven recordings the run loses tracking in a very dark stretch where the n.5 run did not (one run
  each, so not attributed). Not a default: the gate acts on day images too, which is not tested.

---

### 50. Points seen by more than one camera: the offset between a point's rows (2026-12-14; on n.5)

- **Question.** A batch on the filter's observations found that the rows of a point in the cameras other than the
  one that made it carry an offset that stays for the life of the track, which a white-noise row model reads as
  agreement. Is it made by the patch alignment, and would another patch (undistorted, larger, better sampled)
  remove it?
- **Measured** (training recordings; `srif evalmodel` with `EVFITCAM=<c> EVXC=1`: the point fitted on one camera's
  rows, the other cameras' rows read against it, across the epipolar direction, which is free of the distance).
  Right against left: 0.31 px rms, of which 0.165 px (31 %) constant per track; the same from the left against the
  right, on a second day recording (0.160), on the other glasses (0.143) and at night (0.186); RGB against grey 0.21 px (pixels of its half-size
  image). Heavy-tailed: a tenth of the tracks carry 63 % of it, the median offset is 0.08 px. It does not depend on
  which camera the template was cut in (left 0.177, right 0.174, RGB 0.172 px), nor on the template's age. It is
  larger for far points (0.21 px) than near ones (0.11 px).
- **What every camera's rows share** (own tracks as well): noise new in each frame 0.14 px, a part that changes
  within 1-4 px of displacement 0.11 px, a slow part about 0.17 px after 30 frames. The other camera adds the
  constant on top.
- **Ruled out.** The pixel grid and the JPEG blocks (0.005 px); a pattern fixed in the image (0.03 px at cells of 8
  to 64 px; the RGB camera has one of 0.10 px, its calibration); a smooth pattern free in every second or frame; a
  radial lens effect (the offsets are isotropic); the step floor along edges; the image motion (the parasitic-light
  ghost pulls in the mean, the persistent part does not depend on the speed); the square-root intensity scale.
- **Matcher variants on raw stereo pairs** (a numpy copy of the alignment; 40 pairs of consecutive frames, about
  1500 points; the template cut once, matched in the other camera in both frames; the persistent part is the
  covariance of the two errors):

  | Variant | Persistent (px) | New in each frame (px) |
  |---|---|---|
  | the filter's alignment (5x5, bilinear, 2x2 warp) | 0.163 | 0.211 |
  | cubic-spline sampling | 0.181 | 0.202 |
  | 7x7 / 9x9 | 0.171 / 0.170 | 0.173 / 0.158 |
  | the pattern through the camera models (no 2x2 warp) | 0.165 | 0.212 |
  | undistorted patch (tangent-plane grid sampled in both images through the models), 5x5 / 7x7 | 0.171 / 0.168 | 0.195 / 0.165 |
  | images smoothed 0.7 / 1.0 / 1.5 px | 0.187 / 0.199 / 0.221 | 0.19 |
  | linear / logarithmic values | 0.182 / 0.162 | 0.23 / 0.21 |
  | blur matched | 0.204 | 0.214 |

  The 5x5 and the 9x9 window find the same offset on the same point (correlation 0.75); neighbours 12 px apart
  mostly do not share it. It grows with the local dynamic range (0.11 px in flat texture, 0.27 px at strong edges)
  and where the two images differ in sharpness. Worst cases in crops: silhouettes against a saturated sky, window
  glass, occlusion edges, a blurred image border (the cameras overlap only at their borders).
- **Verdict.** The offset is a difference of the two images at the scene element, not an error of the alignment:
  no warp, sampling, window or patch shape removes it, the undistorted patch included; larger windows only lower
  the noise that is new in each frame (by a quarter). What can address it is a consistency test between the
  cameras (simulated on the stored residuals: holding back 3 rows and stopping a camera's rows of a point at a
  running mean of 0.30 px keeps 64 % of the cross rows and lowers the per-track part from 0.160 to 0.108 px) or a
  constant per point and camera in the estimator's model.
- **What the filter would gain.** The estimator run again on the stored observation log with edits (one day
  recording; replays are deterministic, a random edit gives the scale): every camera's track its own point moves
  the heading by -0.13 deg/h and the smoothed score by +0.4; an oracle gate (tracks with a mean offset above
  0.25 px dropped, or given a new identity) by +0.10 / +0.08 deg/h and -0.9 / -0.4; as many tracks dropped at
  random by +0.15 deg/h and -0.2. Nothing beyond the random edit: the filter as it is does not lose heading or
  score to the offset on this recording, where a batch on the same rows moved by 0.9 deg/h.
- **Code.** `EVFITCAM`, `EVXC` in `srif evalmodel` (`core/src/evalmodel.rs`).

**Second part (2026-12-14 / 15): what the offset does to the heading, and what it is made of.**

- **The links pull the heading.** Faithful replays of the stored observation log on three day recordings
  (smoothed score / heading in deg/h): as it is 83.7 / -3.06, 90.7 / -0.78, 89.8 / -0.96; with every camera's
  track its own point (links cut) the heading moves positive on each, by 1 to 4 deg/h. A batch on the same rows
  does the same (as it is 82.0 / -3.10, 87.6 / -1.69, 89.2 / -1.28; links cut 90.4 / -0.28, 92.0 / +1.51, 92.3 /
  -0.36). The filter has a positive heading offset of its own that cancels a part, which is why the first part's
  replays on one recording saw nothing; three filter scores cannot judge a remedy, the batch has to confirm it.
- **Stiff extrinsics.** A ten times looser rotation walk for the cameras of one side (`CALROTRW<k>`; the pairs of
  cameras must be able to rotate against each other, one camera alone does nothing) moves the replays' heading to
  -0.92, +0.48, -0.65; ten times stiffer walks to -3.88, -2.21, -1.13. Live on eleven training recordings the
  looser walk is neutral (mean smoothed score +0.1: four gain 1 to 5 points, seven lose 0 to 4). Not a remedy by
  itself.
- **What the offset is made of** (robust, px): a row about its track's median 0.16-0.17; a constant per point
  0.13-0.27; a change between the halves of a track as large as the constant and not predicted by anything tried;
  a part common to the frame 0.06-0.08. The same camera's own rows drift as well; their constant is invisible
  because the point's fit takes it, which is why the offset only shows between cameras.
- **Can clean points be told apart?** Not well. A logistic model on image features (corner response on four
  pyramid levels, brightness, saturation) reaches an area under the curve of 0.71-0.74 for "offset beyond 0.5 px";
  its best half still holds 5.5-12.6 % of such points against 12-23 %. Corner response at the finest level alone:
  0.61-0.68; coarser levels add little. Next to the sky the offset doubles (17 % of the tracks, 35-40 % of the
  squared offset). No class of points is free of it.
- **An exposure-dependent shift in each camera's own rows.** The part common to the frame follows the ratio of the
  two grey cameras' exposures (0.13 px per decade). It is in each camera's own rows, no second camera involved: the
  residuals of a camera's rows about the point fitted on that camera move with the model's ghost share of the light
  (g = eps w / (t_e + eps w)) by about (-0.50, +0.35) px per unit share from frame to frame, the same for both
  sensors, on five day recordings and two devices (40-90 standard errors); slower changes show less (the
  calibration states absorb them). The same displacement in every saturation class and not along the patch's
  bright direction: a displacement of the image, as if the parasitic light's image sat a third of a pixel off. Up
  to 0.3 px (1.2 mrad of apparent rotation) per camera with its own exposure.
- **Batch with that shift taken out of the rows** (score / heading): 87.1 / -1.61, 95.2 / -0.39, 90.5 / -0.78
  against 82.0 / -3.10, 87.6 / -1.69, 89.2 / -1.28; a smaller displacement gains less. Counted from a reference
  exposure (the pattern that is fixed in time left in) about half of the gain remains. The opposite edit is
  symmetric on the recording it was run on: heading -2.06 / -3.10 / -4.14 with the shift out, as it is, added twice.
  On that recording the heading is linear in the size (-3.10, -1.61, -0.87 at 0, 1 and 1.5 times the displacement;
  score 82.0, 87.1, 89.4) and the two directions add: the y part alone (the direction of the grey cameras'
  epipolar lines) moves it by 1.28 deg/h, the x part alone by 0.25. At twice the displacement the heading reaches
  that of the run without links (-0.16; score 90.4).
- **What part of that needs the exposure** (controls on one recording, 82.0 / -3.10 as it is): none of the
  exposure, only the pattern that the twice-size edit leaves fixed in time: 87.4 / -1.43; that pattern's slope
  over the image rows alone: 82.8 / -2.82; its value at the image centre alone, a constant shift of (-0.36, +0.25)
  px of every grey row: 87.9 / -1.30. More than half of the batch's gain is a constant shift of the grey image
  points, a principal-point term (both estimators hold the principal points at factory), the rest follows the
  exposure. Since the heading answers linearly, the size at which it reaches zero measures how much heading error
  there is to cancel, not the displacement: the reading "the batch asks for twice the measured size" does not
  stand. The frame-to-frame differences measure only the part that follows the exposure.
- **Shape per camera.** The right camera's shift is linear in the model's share; the left camera's falls faster
  with the exposure. A factor on the parasitic weight fits it: about 0.35 (left) and 0.7 (right) of the motion
  model's 1 / 89, with displacements near (-0.60, +0.54) and (-0.56, +0.40) px, on four recordings; the weight
  grows with the image row as the model says. Not the mean image motion, not an offset on the reported exposure.
  (A motion-proportional remainder says the model's motion part is 10-20 % small; not followed.) The batch sees no
  difference between the per-camera fit and the common pair (86.5 / 95.4 / 90.1 against 87.1 / 95.2 / 90.5).
- **Live with the displacement in the model** (`PLSGDX<c>`, `PLSGDY<c>`; smoothed, against the baseline): +5.0,
  -0.8, -3.5 points; with the looser walk +2.2, +5.5, -2.0, the heading of the two recordings that carried the
  pull at -0.6 and -0.1. At the size (-0.50, +0.35) without the walk: +4.3, +2.7, -4.8, heading +0.1 and -0.6 on
  those two. One recording (17 minutes) loses in all three: against the baseline run its heading differs by 0.3
  deg, built up in the first 300-400 s and flat afterwards (a transient of the start, not a rate), while its
  extrinsic states stop following the exposure as on the others. Three live scores cannot judge a variant. Open.
- **Clipping.** In the lab (an image re-exposed, the original's templates aligned in it) a pure gain moves nothing
  and clipping at 255 moves the points with saturation nearby by 0.2-0.4 px to the dark side. On the real rows the
  bias is there with that size where the image is saturated at the point (15-43 % of the cross-camera rows).
  Leaving saturated samples out of the alignment (`PHSATMASK`) removes 93-95 % in the lab but a quarter on the
  real rows, and live it does not help (-0.5, -2.8, -0.1 points). Off.
- **Code.** `CALROTRW<k>` for every camera, `PHSATMASK`, `PLSGDX<c>` / `PLSGDY<c>` / `PLSGDREF<c>` /
  `PLSGDK<c>`; all off by default.

---

### 51. The gate, the strike rule and the patch alignment: variants on n.5 (2026-12-16 to 12-18)

- **Frame.** One run is one draw: runs that differ only in rounding (`ROWCHUNKS=0`, `SIMD=0`, `ELIMSEQ=1`) part
  within seconds and end 2-8 points apart, the heading over a loop 0.1 deg apart. Every arm below has four such
  samples; causal score on the night pair sequence_4_10 / sequence_4_11 (n.5: 86.1 / 80.5, sd 2.5 / 2.0).
- **Tapered gate** (`GATETAPER=d`: the gate as a smooth weight between `GATE (1 - d)` and `GATE (1 + d)`, strikes
  by the weight). Pairs of samples part exactly as with the hard gate: the first difference comes before any gate
  count differs. Not a gain, not a cure of the scatter.
- **Stop rule of the patch alignment** (`PHALIGNIT`, `PHALIGNTOL`; the default ends at the first step under 0.01
  px, at most 12 steps). A tight rule shows that part of the alignments do not converge at all; with a damped
  iteration (`PHALIGNDAMP=1`, and `PHXBCONV=2` for the cross-camera alignment) they do. The damped cross-camera
  alignment alone: 85.9 / 80.6, neutral. Every alignment damped: 87.9 / 83.1 at night (+2.2 +- 1.1), but by day
  (sequence_2_11, 1_19, 5_11) 83.2 / 91.9 / 88.9 against n.5's 84.9 / 94.3 / 89.1 (-1.4 +- 0.9); over the five
  recordings 0.0 +- 0.7. The samples scatter as before. Off.
- **Rows of the RGB camera in the newest-frame gate** (item 49's preliminary n.6 lost tracking in one dark
  stretch). There the points followed into the RGB camera collect strikes from its rows (7 % of the rows judged,
  needed for a fifth of the deaths) until too few points are left. `GATEAUX=1`: a failed row of an extra camera is
  removed alone, without a strike, when another row of the point passed and no row of a primary camera failed;
  tracking is kept in every sample. `GATEAUX=2` (removed alone, the strike kept) loses it in every sample:
  rejected. Scores: n.6 87.4 / 84.9; with `GATEAUX=1` and `RGBBLURTE=10` 88.2 / 80.6; with `GATEAUX=2` 84.8 /
  82.5; with `GATEAUX=1`, `RGBBLURTE=10` and the damped alignments 87.8 / 81.5. The fix keeps the gain on one
  recording and gives it back on the other; the damped alignments add nothing to it.
- **The same by day, and two corrections it needed** (2026-12-18). A first day check of `GATEAUX=1 RGBBLURTE=10`
  (sequence_2_11 -3.1, sequence_1_19 -2.2, sequence_5_11 +2.1 against n.5) was confounded twice. (1) The lone
  removal acted on every RGB row, also in well-exposed images, where the row should be gated as before:
  `GATEAUXTE=ms` limits it to images exposed longer than that (or of unknown exposure). (2) A defect: the point
  blur gate tests a new candidate twice (with a default distance, then with the partner camera's), and the
  exposure exemption `RGBBLURTE` was missing at the second test, so 1.5 % of the new candidates were skipped in
  images at or under the threshold. With both (`RGBTEMAX=15 RGBBLURP=1.5 GATEAUX=1 RGBBLURTE=10 GATEAUXTE=10`)
  a recording with no RGB image over 10 ms reproduces n.5 exactly (sequence_2_11, causal and smoothed), which is
  the design intent. Four samples, causal: night pair 88.2 / 80.9 (n.5 86.1 / 80.5: +2.1 +- 1.5, +0.4 +- 1.6);
  by day sequence_5_11 87.7 (n.5 89.1, -1.4 +- 1.6), sequence_1_19 92.9 (94.3, -1.4 +- 1.1), both with stretches
  of RGB images over 10 ms; R_12_10cp 92.1. Over the five recordings -0.1 +- 0.6: tracking kept through the dark
  stretch, no score gain established. This setting is the working reference for the items that follow.
- **Strike decay** (`STRIKELEAK=k`: a point with strikes that the gate judged and kept in k frames in a row has
  its count lowered by one). k = 10: 87.3 / 81.2 (+0.9 +- 1.0); k = 5: 85.8 / 76.7 (-2.0 +- 1.2). Counts are
  lowered 19 000-66 000 times per run, yet the observations of tracks dropped after three strikes move from 4.94
  % to 4.91-4.87 % and from 5.60 % to 5.57-5.54 % (3.99 % to 3.96 % by day): the points that die collect their
  strikes quickly, and the case "two early strikes, a long good run, a third" is rare. Off.
- **Code.** `GATETAPER`, `PHALIGNIT`, `PHALIGNTOL`, `PHALIGNDAMP`, `PHXBCONV`, `GATEAUX`, `GATEAUXTE`,
  `RGBBLURTE`, `STRIKELEAK`; all off by default and the unchanged path reproduces n.5.

### 52. Finds of lost points of keyrigs: why they are refused, two acceptance rules (2026-12-19)

- **Frame.** A lost point kept by a keyrig is predicted into the newest frame and aligned there; the finds of a
  frame are accepted when five or more agree with their median offset within 3 px. Working reference of item 51,
  four rounding samples per arm on sequence_2_11, sequence_5_11, sequence_4_11.
- **The log** (`HISTFINDLOG=<file>`: one line per aligned find with its offset from the prediction, the finds of
  its frame and their median, the outcome, the live points near it). Of 63 000-102 000 finds per recording 39-50 %
  are accepted, 38-50 % are refused as off the frame's median and 10-22 % because the frame has fewer than five.
  The finds off the median are wrong alignments (6.5 px from it at the median; a tenth are accepted later at the
  same offset). Of the finds in frames with too few, a third look genuine, and the offset from the prediction
  tells which: 80-85 % under 0.5 px, half at 1.5-2 px, a tenth beyond 5 px.
- **Two rules.** `HISTNMIN2=1 HISTSMALL=1.5`: fewer than five finds are accepted when their median offset is
  within 1.5 px. `HISTNBR=40 HISTNBRK=2 HISTNBRD=3`: a find within 3 px of its prediction is accepted when two
  live points of its camera within 40 px were already tracked when it was lost. By the log each would accept
  1 900-3 800 more finds per recording, about 70 % of them genuine; the old neighbours add little beyond the
  offset itself.
- **Result, both rules on:** causal 82.8 / 87.5 / 80.5 against 84.9 / 87.7 / 80.9 (-0.9 +- 0.9 over the three).
  The points found again change by -2 %, +2 %, +4 %, not by the 5-15 % of the log: the genuine finds the rules
  add are those the consensus accepts two frames later anyway (median wait), and the frames with an acceptance
  become fewer (-4 to -9 %). No gain; off.
- **Code.** `HISTFINDLOG`, `HISTNMIN2`, `HISTSMALL`, `HISTNBR`, `HISTNBRK`, `HISTNBRD`; with the log on and the
  rules off the runs equal the reference.

### 53. SIFT tracks as further observations of the filter, and their noise (2026-12-19)

- **Frame.** The causal SIFT tracks of item 48 (one rig per second, both grey cameras) written into the tracks
  file beside the filter's own corner tracks; same reference and samples as item 52.
- **At the corners' 0.3 px:** causal 84.2 / 87.7 / 79.5 against 84.9 / 87.7 / 80.9. Level.
- **Most of the rows are never judged** (55-76 %). The probation of new points (`PROB=3`, `PROBST=1`) admits a
  point once its observations span three frames of the window or both cameras see it in one frame; the window is
  the five newest frames and one keyframe, so of points seen once a second only those seen by both cameras at
  once enter (16-31 % of the rows; their later rows follow).
- **Their noise,** from one 3D point fitted per piece of a track against the smoothed poses: core sigma 0.27-0.31
  px against 0.22-0.25 for the filter's own rows measured the same way (ratio 1.25), growing with the SIFT scale
  as 0.225 + 0.036 x scale px (a factor 1.8 over the range), with heavier tails: at 0.3 px the gate would cut
  8-12 % of the rows against 2.6-4 % of the filter's own; it cuts the same share at a uniform 0.55 px or at 1.45
  times the scale law. In the runs at 0.3 px the judged SIFT rows sit in tracks dropped after three gates two to
  three times as often as the filter's own.
- **A sigma per row.** Lines `O id [cam] x y sigma` after a frame's block of the tracks file are further
  observations of that frame with their own sigma; `OSIG=k` scales them. With every sigma at 0.3 px the run
  equals the one with the rows inside the block. At 1.45 x (0.225 + 0.036 x scale): causal 83.8 / 89.2 / 82.1
  (+0.5 +- 0.9 against the reference); the rows in dropped tracks fall to the filter's own level on two
  recordings and stay twice it on sequence_2_11. Level again: the admission is the limit, not the weight.
- **Not tried:** a point admitted on a single view and kept until its next view a second later.
- **These runs carried no tie across a revisit** (found 2026-12-20, item 56).

### 54. Grey-camera corrections judged on recordings outside their fit (2026-12-19 / 20)

- **Frame.** Reference: n.5 with the corrected gate of item 51 (`RGBTEMAX=15 RGBBLURP=1.5 GATEAUX=1 RGBBLURTE=10
  GATEAUXTE=10`), four rounding samples per arm, causal score and heading against the control points. Candidates:
  the exposure displacement of item 50 (`PLSGDX/Y` of both grey cameras at -0.50 / +0.35), the same with the
  constant shift measured by day on the first glasses (`PLSGDCX/Y`), a constant shift fitted on control points
  and loops of other recordings of those glasses, and the photometric smear length 1.1 (`PLSSMEARP`).
- **Fitted shift, five recordings that had no part in the fit:** R_11 99.9 -> 99.6, sequence_2_12 60.7 -> 76.5,
  sequence_3_18 90.2 -> 79.9, sequence_3_17 86.3 -> 68.2, R_13 91.8 -> 89.0; the rms of the heading rate goes from
  1.33 to 1.56 deg/h. It does not transfer.
- **Exposure displacement, then with the measured constant shift too** (reference / first / both):
  sequence_3_17 86.3 / 83.6 / 71.5, sequence_3_18 90.2 / 86.2 / 84.5, sequence_2_12 60.7 / 70.1 / 73.3, R_13 91.8
  / 91.9 / 94.4, R_11 99.9 / 99.8 / 99.8. With the three recordings the values came from, the mean change over
  seven (R_11, at the ceiling, left out) is +0.8 and +0.1. Each correction pushes the heading rate one way (positive); it helps the recordings
  whose rate is negative and hurts those of set 3, whose rate is already positive.
- **The batch on the filter's observations agrees.** sequence_3_18 (score / heading deg/h): 93.5 / +0.59, with
  the displacement 88.2 / +1.16, with both 84.2 / +1.60: the filter's loss step by step. R_11: 99.6 in all three,
  heading -1.27 / -1.01 / -0.75. The loss on set 3 is in the corrections, not in the filter's handling of them.
- **Smear length 1.1:** +0.3 +- 1.0 over six recordings; the rms of the heading rate 1.51 -> 1.64 deg/h. Neutral.
- **Verdict.** None enters the reference. Open: what sets the sign of the heading rate between recordings of
  one pair of glasses (-2.6 deg/h on sequence_2_12, +0.7 on sequence_3_18).

### 55. How many keyrigs, and for how long (2026-12-19)

- **Schedule as it is** (`HISTN=8`, `HISTFAR=10` m, `HISTAGE=120` s; sequence_2_11): a third of the keyframes
  become keyrigs (1113 of 3479); 458 leave by distance, 648 by the thinning to eight, none by age. About seven
  are alive, each for about 7 s; a lost point is found again 2 s later on average.
- **Cost:** about 2 ms per keyrig alive and frame (six dense columns each): 70 ms per frame at 7 alive, 118 ms at
  31.
- **More of them** (one run each; the reference's four samples give 84.9, this sample 87.5): `HISTN=16` 79.6,
  `HISTN=32` 81.9, `HISTN=32 HISTFAR=1000 HISTAGE=600` (31 alive) 81.6. The last has the smallest miss at the
  recording's loop (heading -0.14 deg, position 0.17 m against -0.19 deg, 0.32 m) and finds fewer points again
  (32 000 against 49 000: the templates of old keyrigs do not match after minutes). No gain by score; default kept.

### 56. Loop ties from the SIFT rows: the reader's gap limit (2026-12-19 / 20)

- **Finding.** The tracks reader makes a new point of a track seen again after more than `GAPMAX` frames (30 by
  default, 300 = 30 s in `run.sh`). The SIFT tracks of item 53 keep one identifier across a revisit, but no row of
  a second visit ever met the point of the first: in a gate log (`GATELOG`) of sequence_2_11, none of the 123 548
  tracks-file rows of the second pass of its loop belongs to a point older than 87 s.
- **Limit lifted** (`GAPMAX=30000`, on top of item 53's rows at their measured noise): 1350 rows of 158 points of
  the first visit are judged in the second, 93 % kept, median whitened residual 0.47. Four samples on
  sequence_2_11: causal 92.7, smoothed 90.6 against 84.9 / 85.2; heading miss at the loop -0.10 deg against -0.29
  (the batch with the same ties: 97.9, -0.01 deg); position miss unchanged at 0.3 m.
- **Not causal as it stands.** A point outlives the gap because the reader has seen in the whole file that it
  returns. The causal form keeps such a point in a long-lived keyrig and ties it by its identifier; not built.

### 57. A start at rest slides along tilt and accelerometer bias; `RESTPH` (2026-12-20)

- **Finding.** In a start at rest (1.5 s, dark, glasses held in a hand) the filter's vertical moves 5 deg away
  from the accelerometer's and the accelerometer bias grows from 0.23 to 0.85 m/s^2 against a prior of 0.1, with
  photometric points made without parallax; violent handling follows and the point-count rule declares a loss
  20 s in, on an estimate that is already off. Runs of one configuration are bit-identical, so the outcome was
  counted over the rounding samples and two small noise perturbations of the first 300 frames: lost in 21 of 28
  runs with `GATEAUX=1`, 4 of 18 without it but with colour images, 0 of 4 without colour images. What pulls the
  bias is not identified.
- **Remedy by a setting.** `RESTPH=1` (item 13: no photometric points until the device moves): 0 lost of 16, and
  the full run keeps one segment; a run whose start is not still is unchanged bit for bit. `BA0=.03` (a tighter
  first-state accelerometer-bias prior) also removes the loss (0 of 28) but moves every run a little; not taken.
  `RESTPH=1` is part of the default since (6.2).

### 58. A longer window for the point-count rule mid-run (`TRKPTSWINRUN`, 2026-12-20)

- **Why.** On a vehicle the count of well-tracked points sits at the rule's threshold for seconds (a look into
  the cabin; a tunnel), and whether the 3 s window fires is decided by single frames: on one tram ride the loss
  appears or not between rounding samples, in the baseline configuration as in the new one. After a loss no
  restart holds on the moving vehicle, so the bridge becomes long.
- **Tried.** `TRKPTSWINRUN=s`: a window of its own for a loss mid-run (a start not held is judged as before).
  With 10 s two tram rides are tracked in one segment (6 s is not enough).
- **Result: not an improvement, off.** Tracked through, the distance across the ride is 3-4 % short of GPS and
  the heading is lost by degrees (a passing train fills the view), so the part before the ride ends up 22-40 m
  from where a GPS-conditioned bridge puts it; no better than an inertial bridge horizontally. The switch removes
  the draw, not the weakness.
- **Leads, not built.** The bridge's barometer condition looks biased when an end of the bridge lies inside a
  moving vehicle (height misclosure 0.8-2 m at 7-8 m/s, 0.0-0.4 m with both ends at rest); the bridge takes the
  end velocity on the vehicle as exact (moving the start back to where the tram is slow cuts the inertial miss
  from 66 m to 15 m on one ride, not on the other); the walking-speed tests refuse correct restarts on a vehicle.

### 59. The three vehicle leads of item 58, built and tested (2026-12-20/21)

All three are in the code behind switches that are off. The test bench: 121 artificial 30 s gaps cut into rides
the filter tracked through (trams and funiculars), plus the 9 real bridges on vehicles; references are the
tracked run itself, the bridge's own inertial height change (good to about 0.5 m) and GPS fixes inside a gap,
which are no part of the bridge's prior (good to 5-10 m).

- **Barometer condition with an end on a vehicle (`BRGBAROV`): not adopted.** The idea was to refer the pressure
  of a fast end to a reference outside the ride. On the bench the innovation against the inertial height change
  is +0.04 m mean / 0.48 rms with the end's own samples and +0.93 / 1.12 with the reference (on foot to
  vehicle), equal the other way round (+0.36 / 0.97 against +0.36 / 0.92), and no cabin offset shows above what
  the judge resolves. The reference inherits the error of the tracked height on the vehicle (a funicular climb
  tracked 21.9 m against the barometer's 23.75 m: own samples -0.06 / 0.38, reference +1.60 / 1.65). The earlier
  sign in its favour, a height misclosure across the ride going to zero, was nearly what the switch conditions
  on. The real lead is the tracked height on a vehicle, several per cent short; not built.
- **End state on a vehicle (`BRGENDV=2.5 BRGENDBG=1e-3`): proposed, moderate confidence.** In a gap whose solve
  with exact ends is inconsistent, the speed of an end faster than 2.5 m/s becomes an estimate (5 % along the
  velocity) and so does its gyroscope bias. Real gaps, fixes not applied, sum of the distances to the fixes'
  displacement over the 9 bridges: exact ends 261 m, speed only 179 m, gyroscope bias only 196 m, both 165 m
  (heading rms 3.90 -> 2.85 deg). Bench, fixes inside the gap: 10.4 m -> 8.8 m (better in 14 gaps, worse in 2);
  against the tracked run the same model is worse (9.0 -> 9.7 m, worse in 44, better in 26): the two references
  disagree on the speed part, and the tracked run shares the low speed of the ends (scaling the fast end's speed
  up with exact ends helps monotonically, +3 % to +8 %). Gaps with slow ends are unchanged bit for bit; loosening
  the gyroscope bias at slow ends makes bridges worse (32 -> 99 m in one), so it belongs to fast ends only. Not
  tested: a bad fast end with a truth; vehicles other than trams and funiculars.
- **Restarts on a vehicle (`VIAHAND=90`): not adopted.** The lost segment hands its velocity to the starts after
  it, so a start on a moving vehicle can pass the tests. The mechanism works (restarts hold on the tram), but as
  a product it is one gain, one loss and one tie against the fixes inside the gap, all near what GPS resolves; a
  segment restarted in a tunnel hands on a poor velocity.
- A rebuild of the unchanged source gave the same binary byte for byte, and every bridge solve and filter run
  repeated bit for bit.

### 60. The filter-exact batch with tied SIFT tracks, drift knots and a loop step, on the training set (2026-12-20/21)

- **What it is.** The batch adjustment started from the filter's smoothed result and full calibration, on the
  filter's own observations, with the SIFT tracks of item 53 tied across revisits; drift knots at least
  30 s apart (scale knots off); one pass. Every frame where the projection fits in memory, every second
  frame (0.2 s) elsewhere. Before the pass, each loop of the recording is measured on the start trajectory and,
  if it passes an acceptance rule and misses significantly, closed there (heading first, then position, spread
  over the time between the visits).
- **Training table** (score, 13 recordings with control points; sequence_5_12 with the corrected labels):

  | recording | filter, smoothed (start) | plain batch | tied + knots + loop step | SLAM Dunk batch | rate |
  |---|---|---|---|---|---|
  | R_11_5cp | 99.8 | 99.6 | 99.8 | 97.0 | all |
  | R_12_10cp | 93.4 | 89.2 | 89.1 | 82.1 | all |
  | R_13_15cp | 92.1 | | 96.3 (94.8 without the loop step) | 90.7 | 0.2 s |
  | sequence_1_19 | 93.8 | 97.6 | 97.1 | 94.5 | all |
  | sequence_1_20 | 96.3 | 95.4 | 98.0 | 91.1 | all |
  | sequence_2_11 | 87.6 | 87.6 | 97.9 (97.4 at 0.2 s) | 95.0 | all |
  | sequence_2_12 | 65.6 | | 66.9 | 72.8 | 0.2 s |
  | sequence_3_17 | 87.0 | | 89.2 | 87.4 | 0.2 s |
  | sequence_3_18 | 92.0 | | 96.4 | 88.5 | 0.2 s |
  | sequence_4_10 | 83.1 | 89.8 | 90.9 | 90.6 | all |
  | sequence_4_11 | 81.5 | 88.6 | 91.6 | 93.6 | all |
  | sequence_5_11 | 87.5 | 84.0 | 84.8 | 87.2 | all |
  | sequence_5_12 | 74.6 | 77.3 | 78.8 | 69.0 | all |
  | mean | 87.3 | | 90.5 | 87.7 | |

  Against the filter: better on ten, equal on one, worse on R_12_10cp (-4.3; the batch's heading rate there is
  -1.4 deg/h and its scale 0.9973; the plain batch loses the same) and sequence_5_11 (-2.7).
- **The drift knots change nothing here.** Where runs with and without them exist on the same input (R_12_10cp,
  sequence_1_19, sequence_1_20), the two trajectories agree to 0.2 mm after a rigid alignment (a rotation about
  the vertical of 0.10 to 0.18 deg): the knots are the neutral over-parametrization they were designed as, and
  the pass reaches the same optimum without them.
- **What moves the score** is the tie across a revisit (sequence_2_11 87.6 -> 97.9, sequence_1_20 95.4 -> 98.0)
  and the batch itself at night (sequence_4_10, 4_11: +7 to +10 over the filter).
- **Every second frame** costs half a point where both exist (sequence_2_11: 97.9 -> 97.4, ATE 0.179 -> 0.182 m)
  for a third of the wall time and half the memory (2768 s, 21.1 GB -> 961 s, 10.1 GB).
- **Loop step.** A revisit track is tied only if its rows meet within 3 px on the start trajectory, so a loop that
  misses by more than a few decimetres loses its ties and stays open. On R_10_hard (no control points; two
  loops, 0.45 m and 1.19 m at the start) the pass as it was kept 44 % of the long-span ties and left the second
  loop 0.41 m open; with the corrected start it keeps 94 % and both loops close to 0.05 m, within their
  measurement errors (ATE against the pseudo ground truth 1.004 -> 0.980 m). R_13_15cp: loop 0.55 m at the start,
  0.30 m without the step, 0.17 m with it (0.13 m of it vertical). On sequence_2_11 the 0.32 m miss was inside
  the gate already and the step is harmless.
- **Acceptance rule:** at least 20 tracks, 60 s between the visits, at most 30 % of the rows beyond 8 px in either
  visit, median residual at most 1 px, tilt of the fit at most 1 deg, jackknife errors at most 0.15 deg and
  0.15 m; corrected only when the miss is beyond three errors and beyond 0.30 deg or 0.15 m. The six acceptance
  thresholds were fixed before the loop table was read, the two minimum misses after it. It rejects an episode
  of bad matches on sequence_2_12 (half the rows beyond 8 px, a fit needing 7 to 10 deg of tilt, rows of one
  track jumping by tens of pixels between consecutive seconds) that a looser rule would have taken for a 4.6 m
  loop.
- **Not tested:** recordings with several overlapping loops; recordings joined by a bridge (the input builder
  does not take segmented trajectories). The batch's own loop stage reaches the same closure at twice the time
  ([parked.md](parked.md) N).
- The batch solver is not bit-reproducible run to run (2e-9 m on a 300-rig cut, 2e-6 m on a 3000-rig cut).

### 61. Strictly causal ties across a revisit: place rigs (`PLACE`, 2026-12-21)

The SIFT rows of item 56 were used with hindsight: the reader kept a point through a gap because the whole file
says it returns, and the tracks were merged over the whole recording. This item makes the ties causal.

- **Scheme.** A tracker that looks backwards only (rigs every 0.2 s) names place frames along the way (every 3 m
  of path or 0.6 rad of turn, at most 32 standing, thinned with age) and searches revisits only among the place
  frames that stand. In the filter a place frame becomes a historical keyrig that holds its pixels (6 pose
  scalars in the dense block); a later row that matches a pixel of a standing rig at least 30 s older makes a
  point hosted in that rig. Nothing else is carried between the two visits. Switch `PLACE`, off in the binary, `PLACE=2` in the Aria profile since 6.2;
  binary `srif_xc35`; the default path and the path with the stored rows are bit-identical to the binaries
  before.
- **What was tried first and dropped:** holding the points themselves dormant in the window (`HOLD`). With
  10000 held points sequence_2_11 scored 65.4 (87.5 without the rows) at 1.5 times the time: every frame
  elimination works on every held point, and the held points dilute what each knows. Kept only as a
  short-gap option, off.
- **Result, means of four rounding samples, causal / smoothed score, without the rows -> with place rigs:**
  sequence_2_11 84.9 / 85.2 -> 93.3 / 93.5 (the rows used with hindsight: 92.7 / 90.6); R_13_15cp 91.8 / 91.2 ->
  96.2 / 96.0 (a 12-minute loop tied); R_12_10cp 92.1 / 91.9 -> 94.2 / 94.7; sequence_4_11 (night) 80.9 / 81.4 ->
  81.8 / 82.4; sequence_5_11 87.7 / 87.9 -> 86.8 / 86.1. No loss of tracking in 20 runs. The spread between
  rounding samples on sequence_2_11 falls from 5.7 to 1.1 points. Loop of sequence_2_11: position miss 0.02 to
  0.08 m (0.31 m without the rows).
- **Cost:** 1.93 times the time per frame measured alone (52 -> 100 ms on sequence_2_11), all from the width of
  the dense block (mean 135 -> 318 columns with 32 rigs); the tie observations are 9 per frame. With 16 rigs
  half of the added time comes back, but the 12-minute loop of R_13_15cp is then not found by the tracker.
- **The loss on sequence_5_11 (a funicular ride), and how it was found.** Full-length runs could not locate it:
  the ride scatters the result between rounding samples of one configuration. Runs cut at 260 s, five to
  eight rounding samples per arm, with the straight distance between the poses at 5 s and at 257 s as the
  measure, paired by sample against the arm without tracks: with the tracks -0.43 +- 0.17 m of 203.5 m; with
  the place frames only and no tie row -0.62 +- 0.09; the same with no rig ever standing -0.67 +- 0.28; without
  the place frames of the ride and the station -0.04 +- 0.12; without those before the ride -0.38 +- 0.08. So it
  is neither the ties nor the standing rigs but the place frames of the ride themselves: a place frame is a
  forced keyframe, and its rig is made instead of an ordinary keyrig, so the frame's own points are not taken
  along; on a vehicle every frame is a new place. Until 120 s (the standstill in the cabin, where most tie rows
  of this recording lie) all runs agree to 0.02 m.
- **Rule adopted for the tracks:** no place frame while the stored trajectory was faster than 2 m/s within the
  last 60 s (a filter over a finished tracks file, past only). On sequence_5_11 it drops 73 of 896 place frames
  and restores the leg (-0.03 +- 0.19 m, five samples); on the four other recordings it drops nothing.
  **Open:** a place rig that also keeps the frame's points (the repair in the filter; it may also gain on
  walkers in new territory); a rule tried on paper and rejected: no tie while the stored trajectory is at rest
  (walkers stop often and most tie rows lie at or just after a stop: it would drop 59 to 94 % of them).
- **What stays different from a live system:** the place rule and the choice of revisit candidates read a
  stored causal run without the rows, not the run that consumes them. With `PLACE` the end of a corner track
  is learned one frame late instead of read from the file (the base configuration reads it from the file); a
  run with the switch and no tie is therefore not bit-identical to one without it (leg of the cut runs
  -0.23 +- 0.14 m, three samples).
- **Logging added with it:** the observation log has three more columns per row, the upper-triangular square
  root of the photometric alignment's Hessian (zeros where no alignment measured the row); a tie log names the
  place rig and the file identifier of every tie point.

### 62. The SIFT tracker in Rust, running inside the filter (`LIVESIFT`, 2026-12-22 / 23)

Item 61's tracker was a Python program run before the filter on a stored causal trajectory; its rows were read
from a file. This item puts the tracker beside the filter, fed by the trajectory the filter is building.

- **Built.** Crate `srif/sift` (a SIFT extractor, a matcher with a five-point consensus, the tracker with the
  place-frame rules of item 61) and `core/src/livesift.rs`, which hands the tracker the front end's images and
  the state predicted for the frame and passes its rows to `place.rs` in process. Switch `LIVESIFT=1` in place
  of the tracks file (`LIVESIFTTHREADS`, `LIVESIFTDELAY`, `LIVESIFTPRE`, `LIVESIFTROWS`, `LIVESIFTOPT`,
  `LIVESIFTLOG` for the row log; see `core/README.md`). Without the switch the output is unchanged bit for bit.
  It is not meant to equal the Python tracker number for number.
- **Against the Python tracker on the same stored trajectory (sequence_2_11):** features per image 707 / 705,
  place rigs retired at the same rig in 1086 of 1086 cases, accepted image pairs 77997 / 77992, revisit pairs
  789 / 781, tie rows 134087 / 133422. An eight-point consensus had lost 5.7 % of the pairs; the five-point
  solver brought them back.
- **Scores, thirteen training recordings, one run each, causal / smoothed mean:** tracker inside 88.6 / 88.8,
  stored rows of the Python tracker 88.9 / 89.0; difference per recording 5 up, 8 down, standard error 0.7: no
  resolved difference. A run repeats in every column over thread counts (5 + 3 against 6 + 6 threads).
- **Review of the two implementations side by side:** no regression found. One defect repaired: a feature
  whose ray is not finite or lies far outside the camera model (norm of the normalised ray at or above 15) is
  now left out before matching. In both implementations the set of ties is decided mostly by the thinning of
  the place rigs (item 64).
- **Default since 2026-12-24** (baselines 6.1 and 6.2, `srif/profiles/aria.env`); no Python tracker is needed or in the tree.
  The row log replaces the tracks file as the input of the export for the batch.

### 63. Speed of the filter with the tracker inside (2026-12-22 / 23)

Two rounds, both with bit-identical output (checked on cuts of 3000 frames against the binaries before, with
the tracker inside and with stored rows).

- **Round one** (the estimator): 105.5 -> 85.3 ms per frame on sequence_2_11, alone, six threads.
- **Round two** (the tracker): its work per frame 46.4 -> 23.6 ms. Whole runs on sequence_2_11, estimator +
  tracker threads: 6 + 6 alone 97.5 -> 88.0 ms per frame, 8 + 4 alone 93.8 -> 85.2, three runs side by side at
  5 + 3 each 178.7 -> 140.3; with stored rows 82.3 -> 82.1 (the estimator was not touched). Least thread
  count under 100 ms in the mean: 4 + 2 (93.9); at 8 + 4 still 16 to 19 % of the frames take over 100 ms.
- **Switches that change the output, off by default:** `RTSSTEP=1` (the smoother's record taken from the last
  solve iteration, one of three linearizations per frame less: causal output identical, smoothed moves 12 µm
  in the mean and 2.8 mm at most on sequence_2_11; 82.3 -> 76.0 ms at 8 + 4), `LIVESIFTOPT=up=0` (79.9),
  `GATEMIN=100000` (68.9), `PLACEN=16` with `LIVESIFTOPT=pn=16` (66.0); 600 features instead of the default
  gave nothing. None of them is scored. A run without `RTS=<file>` makes no smoother record at all (about
  7.7 ms per frame, estimated from the profile, not timed).

### 64. Which place rigs stand: thinning on a fixed clock, older revisit candidates (2026-12-23 / 24; off by default)

- **Finding of the review (item 62).** With at most 32 standing place rigs the rule that chooses which one
  leaves decides the ties, and the rule of item 61 depends on the trajectory: between rounding samples, or
  between the tracker inside the filter and the tool on a stored trajectory, only 26 to 38 % of the tie rows
  were common.
- **Thinning on a lattice** (`LIVESIFTOPT=thin=1,lsync=0`): a place rig gets the level of the coarsest tick
  of a fixed clock (2 s times a power of two) passed since the rig before it, and a rank that grows with the
  level and falls with age; the lowest rank leaves, and a candidate that would itself rank lowest is not made
  a place rig. With it 96 to 100 % of the tie rows are common between trajectories, the place frames fall to
  a fifth (1099 -> 223 on R_13_15cp) and the tie rows grow by a tenth. Old revisits (over 120 s) become
  reproducible, not more numerous: the bound of 32 costs 40 to 90 % of them. `PLACEWAIT=1` in the filter: a
  retired rig still waiting for its points does not count towards the bound.
- **Revisit candidates** (`candang=1,ncandold=1`): the view-angle test before the choice of candidates, and
  one candidate reserved for a rig older than 120 s. Accepted pairs +71 % (R_13_15cp) / +40 %
  (sequence_2_11), tie rows +38 % / +14 %.
- **What does not matter (measured):** gross pairs across cameras (37 of 41 942 tie points on R_13_15cp, 4
  used). Wrong ties there are ties on the sky, about 2 % of the used tie points; the gates refuse 83 to 97 %.
- **Scores, four rounding samples per arm, mean (lowest to highest), causal / smoothed** (X0 defaults, A
  thinning + `PLACEWAIT`, B = A + candidates):

  | recording | X0 | A | B |
  |---|---|---|---|
  | R_13_15cp | 89.5 (87.3-92.3) / 88.9 (87.0-91.7) | 92.7 (91.8-93.7) / 92.5 (91.3-93.8) | 93.7 (93.1-95.0) / 93.4 (92.9-94.4) |
  | sequence_2_11 | 93.1 (92.5-94.2) / 93.5 (92.5-94.7) | 92.3 (91.8-92.9) / 93.0 (92.5-93.4) | 92.4 (91.8-92.7) / 92.7 (92.3-93.2) |

  R_13_15cp: both arms above the defaults in every sample, with half the spread. sequence_2_11: both 0.7 to
  0.8 lower in the mean, inside the spread of the defaults. Two more recordings,
  causal score, four samples (sequence_3_18 three): R_12_10cp X0 94.7 (94.3-95.0), A 92.3 (91.8-93.1), B 90.9
  (88.8-92.5); sequence_3_18 X0 93.2 (91.9-94.2), A 87.7 (82.1-92.1), B 88.4 (84.9-90.9). Mean of the four
  recordings: X0 92.6, A 91.3, B 91.3. **Decision: the options stay off.** Vehicle recordings, the other glasses
  and restarts are not checked with them.
- **Repeated on top of item 65's switches, R_13_15cp only (two samples, causal / smoothed):** A 91.8 / 92.2 and
  94.6 / 94.3, B 92.7 / 92.7 and 93.5 / 93.8, against 84.9 / 84.5 (four samples) without the options. The
  other recordings are not repeated yet.

### 65. A tie point's pixel in its place rig: estimated intrinsics and the parasitic-light shift (`PLACEINTR`, `PLACEPLS`, 2026-12-24 / 25)

- **Symptom.** With the tracker inside the filter (item 62) sequence_2_12 scored 55.6 causal in the mean of
  four rounding samples against 60.6 with the stored rows, and the loss was one-sided: against the
  stored-rows run the heading slid by -0.19 degrees until 1200 s.
- **Where.** Replays of the run with groups of tie rows left out: without a burst of ties at 755 to 825 s the
  run scores 63.3; without only that burst's rows that join a place rig seen by one camera to a frame seen by
  the other, 63.6. The burst is a walk past one place where every tie is of that kind and in one direction.
- **Cause.** A place rig's pixel of a tie point was stored as the tracker gave it: in the factory intrinsics
  and without the parasitic-light shift. The same point's observation in a frame is moved to the estimated
  intrinsics (focal +0.87 / +0.74 px on this recording) and by the parasitic-light model. A tie within one
  camera cancels most of the difference; a tie from one camera to the other does not, and a run of them in
  one direction turns the heading.
- **Switches** (both off by default in the binary, both on in the Aria profile since baseline 6.2):
  `PLACEINTR=1` moves a rig's pixels to the intrinsics current when the tie point is made; `PLACEPLS=1` gives
  them the parasitic-light shift of their own frame when the rig is made (the rotation part; 147 rigs shifted
  on a cut of 3000 frames, mean 0.35 px, largest 3.8 px). With both off the output is unchanged bit for bit.
- **sequence_2_12, four rounding samples, causal mean (smoothed):** tracker inside 55.6 (54.9); with
  `PLACEINTR` 60.4 (59.8); with both 63.9 (63.4), heading against the stored-rows run within +-0.17 degrees
  and on both sides. Stored rows: 60.6; with both switches 61.0.
- **Tried beside them, one run each on sequence_2_12, no gain:** radial distortion as states with a tight walk
  (`CALINT=0,3,4 CALINDRW=1e-6`) 53.5 without the switches and 58.9 on top of both; choosing the oldest
  eligible place rig instead of the newest (`PLACEOLD=2`) 57.1, the slide stays; with the tracker's matching
  order reversed as well (`LIVESIFTOPT=revold`) 60.1.
- **R_13_15cp is not repaired by them:** 89.5 without, 84.9 with both (lower in all four samples; `PLACEINTR`
  alone 89.7, one run; cause not known). The distance to the stored-rows run there (96.4) is one loop tie:
  at 1200 to 1215 s that run ties to a place rig 718 s old (692 observations) and every run with the tracker
  inside steps 0.10 to 0.17 degrees in heading against it; the tracker inside made the same rig and thinned
  it out before the return. Which rig survives the bound of 32 is a draw (item 64).
- **Thirteen training recordings, both switches on, causal / smoothed mean:** two rounding samples, 87.4 /
  87.4 and 87.1 / 87.5, against 87.2 / 87.3 without (one sample) and 88.9 / 89.0 with the stored rows (one
  sample). On the whole set the switches are not resolved; sequence_2_12 (60.1 and 65.8 against 56.5) and
  R_13_15cp (86.1 and 85.0 against 88.2) repeat their four-sample direction.

### 66. The epipolar segment of a point with uncertain depth, and its width (`PHTEPI`, `PHTEPIU`, 2026-12-25; off by default)

- **`PHTEPI=<px>`** (photometric front end, host camera): while a point's depth is uncertain its alignment in
  a new frame is accepted only inside the epipolar segment of the predicted pose, for the inverse distance
  within `PHTEPIK` (3) standard deviations, fattened by a band of that many pixels; outside it a correlation
  search along the segment is tried, and the observation is dropped if that fails.
- **`PHTEPIU`** (default 3; 0: the fixed band): the band is sqrt(PHTEPI^2 + (PHTEPIU s)^2), s the largest
  standard deviation of the point's predicted place under the estimator's uncertainty of the predicted pose
  relative to the last frame (covariance of the newest frame's states from the factorization of the first
  step of each solve, carried through the inertial prediction). Without a covariance nothing is refused.
- **On the glasses the uncertainty term is nil:** width 3.0000 px in the mean on all thirteen training
  recordings (largest 3.2 to 12.9 px), 2.3 to 4.0 % of the uncertain-depth observations refused, 0.5 to 0.9 %
  found by the search. The two width rules cannot be told apart there.
- **With a fixed band** a fast drone flight (UZH-FPV outdoor_45_1) diverged: a refused observation costs the
  point, and its replacement has no depth. A lead found after this baseline was fixed, not in it: the front end
  predicts a point's pixel with the factory intrinsics while the estimator's points live in the estimated ones
  (the principal point is a state in that profile and had moved by several pixels), so the segment is
  misplaced by more than its band; the width rule is then not the cause.

## Earlier lines, not itemised here

The C++ bracket estimator (`brk.cpp`, retired 2026-11-24, [parked.md](parked.md) D) and its studies are documented in
[BRACKET.md](reports/BRACKET.md), [SRIF_REPORT.md](reports/SRIF_REPORT.md), [DATA.md](reports/DATA.md) (repository root), [D_analysis.md](reports/D_analysis.md), [E_oracle_data.md](reports/E_oracle_data.md),
[set1_scores.md](reports/set1_scores.md) and [set3_scores.md](reports/set3_scores.md) (first score tables, binary `srif_u1`). They are not summarised
item by item in this log (flagged: they were outside the list of sources of this compilation); the Rust port kept
their results as its parity reference ([parked.md](parked.md) D).

## Where the code of the copies is, under the tag

| copy | what is not ported (items) | frozen binaries |
|---|---|---|
| `srif/core_rgb` | `RGBBLUR`, `RGBBLURM`, `RGBBLURL` (22) | `out/jobs/rg_bin/v9` .. `v15` |
| `srif/core_gen` | nothing (it becomes the base) | `out/jobs/gen_bin/i5` |
| `srif/core_night` | `NTBLUR*`, `NTZB`, `NTZN`, `NTZDROP`, `NTMED`, `NTZLOG`, `NTZG` (21, 23); the 2 x 2 `Ob { k, d }` form | `out/jobs/nt_bin/v0` .. `v4` |
| `srif/core_mr` | `PHWINFO` and its parameters (20); the 2 x 2 whitening unless the matcher observations need it | `out/jobs/lp_bin/m0` .. `m6` |

Study scripts and status files stay under [lowlight/nightfix_study/](reports/lowlight/nightfix_study/) and [lowlight/execution_study/](reports/lowlight/execution_study/)
(among them the noise measurement `nt_noise.py`).
