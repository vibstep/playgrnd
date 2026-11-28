# What was tried on the estimator, and what came of it (log, 2026-11-27)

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

---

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
