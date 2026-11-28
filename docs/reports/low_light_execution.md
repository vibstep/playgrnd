# Low light: carrying out the plan (2026-11-27)

This report covers the execution of `report/low_light_plan.md`. Status and gate blocks are in
`out/jobs/lp_status.txt`, scripts are `out/jobs/lp_*`, and outputs are in `out/jobs/lp_innov/` and `out/jobs/lp_logs/`.
The code is in `srif/core_mr` (copy of core_gen, package `srif-mr`; README section "Low light"). Frozen binaries are in
`out/jobs/lp_bin/` (m0-m6).
Marks: **[measured]** = computed here, with the file named; **[reading]** = my interpretation; **[not determined]** = flagged.

## Conclusions (after the user's decision at gate 1.0: weights, blur, reduced oracle)

Official scores: two rounding samples each (the second with `ROWCHUNKS=0`). K = the current default, `build/srif_u6`.

| | 4_11 | 4_10 | night mean (diff.) | 2_11 day | 1_20 day |
|---|---|---|---|---|---|
| K | 79.8 / 83.0 | 81.1 / 89.0 | 83.2 | 89.6 / 94.8 | 63.1 / 65.6 |
| **B2** cross-blurred alignment (`PHXBLUR=1`) | 85.7 / 83.1 | 87.7 / 90.0 | **86.6 (+3.4)** | 93.0 / 94.8 | 66.5 / 62.6 |
| reduced oracle (`MR=1`, returns, delay 0) | 82.5 / 84.4 | 87.9 / 88.8 | 85.9 (+2.7) | 90.1 / 89.3 | 59.0 / 60.0 |
| matcher rigs, no pair accepted (control, 1 sample) | 87.1 | 81.8 | 84.4 | | |
| W1 information weights, uncapped | 71.3 / 75.3 | 90.7 / 84.2 | 80.4 (-2.8) | | |
| W1 capped at today's weight | 76.6 / 86.1 | 88.5 / 83.4 | 83.7 (+0.5) | | |

1. **B2, the cross-blurred alignment, is the one result that holds up** [measured].
   - On 3000 frames of 4_11 it removes 96 % (2-4 px) and 66 % (> 4 px) of the excess correlation losses of smeared
     frames. Overall losses fall from 28.1 % to 21.7 %, and 6.5 % more observations are kept.
   - The along-motion residual above 4 px falls from 0.368 to 0.342 px.
   - Full length, night: +3.4 on the mean of the four runs; both recordings improve (+3.0, +3.8).
   - Day: +1.7 on 2_11, +0.2 on 1_20.
   - Dark test set (path error against our SLAM Dunk batch, m, B2 against K):
     - better on 4_3 (0.32 / 0.38 against 0.46 / 0.38), 4_5 (0.79 / 0.70 against 1.01 / 1.12) and 4_7 (0.27 / 0.30
       against 0.41 / 0.30);
     - 0.03 worse on 4_6 (0.27 / 0.27 against 0.23 / 0.25);
     - 4_2 diverges as K does.
   - With the switch off the binary equals `build/srif_u6` bit for bit.
   - [reading] The night gain is about the size of the run-to-run spread (K's own samples differ by 3 and 8 points). But
     every B2 night sample lies at or above K's second-best sample, and B2 gains on both night and both day recordings.
     Adopting it is the user's decision.
2. **Reduced oracle: no go for the matcher thread, as measured** [measured / reading].
   - Night +2.7: the plan's "in between" band, under its +3.
   - The control (matcher rigs only, no matcher observations) also lands above K (84.4). So the night gain does not
     separate from the spread.
   - Day: -2.5 on 2_11 and -4.9 on 1_20; on 1_20 both oracle samples lie below both K samples.
   - The plan builds step 2 only with no daytime loss beyond 2 points. The dark test set was therefore not run for the
     oracle.
   - This is with delay 0, the ceiling of a matcher thread.
3. **Weights: no go at W1; W2 and W3 not started** [measured].
   - W0 passed: the alignment's gradient matrix does predict the night residuals. Slope 1.13-1.20, floor 0.17-0.19 px,
     residual 0.14 -> 0.36 px across the deciles.
   - Weights built on it lose 2.8 points uncapped. Under their own weights the residuals are no longer flat (0.57-1.21).
   - Capped, the weights are K apart from the top decile.
   - The plan's W2 noise test, checked offline on K's log, would reject 44 % of today's accepted alignments (mostly
     high-contrast ones, whose residual is misfit, not noise).
4. **B1, references chosen by blur: no go for (a) and (b)** [measured].
   - (a): templates older than 3 frames are lost at the same rate whatever the blur of their frame.
   - (b): keyrigs from smeared frames re-acquire about as many points per point held (0.97-1.18 against 1.04-1.40),
     and the existing thinning already removes them within ~7 frames.
   - A frame below 1.5 px comes within 1 s for 87-92 % of night images. B1(c) is used in the oracle's schedule.
5. **B3** depends on W1 (the covariance of the weights) and was not started. After B2 the residual still depends on
   blur along the motion (0.19 -> 0.34 px) more than across (0.19 -> 0.25 px) [measured, `lp_logs/b2_sequence_4_11.txt`].
6. **On the VI-BA observation** (SLAM Dunk's tracks worth ~18 points more than ours for a batch on 1_20) [measured /
   reading].
   - Our photometric points are short-lived. The median life is 1 logged frame at night (5.1 mean, 11 % beyond 1 s) and
     4 frames by day (2_11: 10.3 mean, 22 % beyond 1 s), from the alignment logs.
   - SLAM Dunk's SIFT key-frame tracks span 3.2 s median (32-38 % beyond 5 s; `llr_sift.out`).
   - In the first 3 frames losses are 25-53 %; after that 4-10 %. The short life is set at birth.
   - Step 1.0 found that long-range LoMa matches do not disagree with our relative poses beyond a 0.1-0.3 deg floor.
     That bears on a filter, not on a batch.
   - Track length is the measured difference. The cause of the 18 points is not determined.

## Step 1.0: conclusions

1. **Step 1.0 gate: ambiguous, handed back. Nothing beyond it was started** (no `srif/core_mr`, no build, no GPU use).
2. **Chain pairs (2, 5, 10 and 30 s): no go** [measured]. With the camera extrinsics the filter ends with, the LoMa matches
   fit the filter's causal relative pose as well as, or better than, the SLAM Dunk batch's.
   - Correction from the filter's pose against correction from the batch's: 0.8-1.0 times (median).
   - The filter's correction is the larger one on only 30-56 % of the pairs.
   - This holds on sequence_4_11 and sequence_4_10 (night), on sequence_2_11 (day), and for both inlier selections.
   - These pairs are most of the oracle's design (`MRCHAIN`). As measured here, they carry no correction the filter lacks.
3. **Returns after a turn (gap ~13 s, baseline 0.27-0.43 m): a small excess, whose size depends on how the inliers are
   chosen** [measured].
   - Rotation: the filter's correction is 1.1-1.5 times the batch's (0.12-0.21 deg against 0.08-0.18 deg).
   - Relative position across the baseline: the filter's correction is 1.6-2.1 cm against the batch's 0.3-1.2 cm.
   - At night, with inliers chosen by the filter's own poses (the causal choice), that position excess is only 1.3-1.5 times.
   - With inliers chosen by the batch it is 4-4.5 times; by day it is 3.5-4.5 times with either choice.
4. **The plan's go test does not separate the filter from the batch** [measured]. The test was: the filter disagrees with
   the fit by more than twice the fit's formal sigma.
   - The batch fails the same test on 70-100 % of the pairs.
   - The formal sigma is right for random noise: fitting two random halves of each pair separately gives a median z of
     1.4-1.9, against 1.54 expected for 3 degrees of freedom.
   - But every pair also carries a systematic error of 3-4 formal sigmas (0.08-0.4 deg in rotation). This floor is as
     large as the filter's own relative error against the batch (0.10-0.34 deg).
   - So the plan's hope of "an order of magnitude to gain" (filter 0.18 deg per 5 s window, LoMa 0.01-0.02 deg per pair)
     is not supported: the matches cannot resolve relative rotation below about 0.1-0.3 deg.
5. **Where the floor comes from** [measured / not determined]:
   - Not the pixel convention: shifting every key point by +-0.5 px leaves the floor and the residual sigma (1.20-1.22 px)
     unchanged. Check 1.4.1 of the plan is therefore not decided by this test.
   - Partly the camera extrinsics. The filter moves cam0 by 4.4-5.1 mrad from its factory value (3.4 mrad by day).
     At factory calibration, pairs between different cameras have 2.5 times the floor of same-camera pairs. With the
     filter's extrinsics, the filter-side corrections drop by 20-40 % at 2 s.
   - The rest (intrinsics and distortion, LoMa key-point bias, the batch's own error): not determined.
6. **The decision is the user's** [reading]. Either stop steps 1.1-2 (the lag classes say no). Or run a reduced oracle:
   returns only (`MRHISTN`, no chain), with the filter's calibration states. That is the one class with a correction, and
   the correction is at the centimetre / ~0.05 deg level over the floor. Its effect on the score cannot be estimated
   from step 1.0.
   - Steps 3 (weights W0-W3) and 4 (blur B1) do not depend on 1.0 in the plan. They were not started, because the brief
     says to stop at an ambiguous gate.

## Step 1.0: what was done

Script `out/jobs/lp_innov.py`, which is `llr_eval.py` with the reference replaced. Inputs are the Focused check's match
files (`out/jobs/llr_loma/<seq>/matches`, read only) and the filter's trajectories:
- `out/srif/sequence_4_11_S4K{,2}.txt` and `sequence_4_10_S4K{,2}.txt`;
- for day, a new default run `out/srif/sequence_2_11_LP0D` (plain `srif/run.sh`, `build/srif_u6`; rpe 5 s 0.064 m, ATE 0.291 m).

The trajectory stamps are the image stamps (366 / 443 / 382 of 366 / 443 / 382 grid times found within 2 ms) [measured].
The trajectory line is the newest frame's estimate right after its solve (`main.rs:359`), so it is causal [reading].

For every rig pair:
- **Inliers**: below 3 px against the batch's epipolar segment (as in the Focused check), or, in variant `lp_innov_sel.py`,
  chosen by the filter: 4 px gate on its poses, fit, then 3 px around the fit.
- **Gate acceptance** against the filter's poses.
- **Correction fit**: one 5-parameter correction of the relative body pose (rotation, translation direction), fitted
  jointly over the four camera combinations to the transverse residuals. It is fitted once from the filter's pose (F)
  and once from the batch's (B).
- **Formal covariance**, and a split-half check of it.
- **Camera calibration**: factory, or (`LPCAL`) the filter's final extrinsics from its log, used for both F and B.

Diagnostic runs:
- `LPSHIFT=+-0.5`: pixel offset.
- `LPCOMBO=same|cross`: camera combinations.

Summaries:
- `lp_innov/<seq>{,_sel}{,_cal}.out`: tables with z values and shares.
- `lp_innov_sum.py`: the same in degrees and centimetres.

Medians, `_cal` (filter extrinsics); each cell is F / B (deg), for batch-selected | filter-selected inliers [measured]:

| class | 4_11 rotation | 4_10 rotation | 2_11 (day) rotation | filter minus batch directly, 4_11 / 4_10 (deg) |
|---|---|---|---|---|
| 2 s | 0.097 / 0.124, 0.129 / 0.183 | 0.113 / 0.137, 0.153 / 0.191 | 0.124 / 0.135, 0.153 / 0.151 | 0.12 / 0.17 |
| 5 s | 0.171 / 0.215, 0.223 / 0.302 | 0.188 / 0.186, 0.212 / 0.270 | 0.174 / 0.197, 0.188 / 0.236 | 0.17 / 0.21 |
| 10 s | 0.285 / 0.280, 0.317 / 0.386 | 0.202 / 0.258, 0.286 / 0.402 | 0.191 / 0.288, 0.265 / 0.408 | 0.23 / 0.19 |
| return | 0.127 / 0.079, 0.140 / 0.134 | 0.169 / 0.114, 0.208 / 0.180 | 0.116 / 0.088, 0.122 / 0.104 | 0.10 / 0.10 |
| return, transverse cm | 2.07 / 0.29, 1.62 / 1.05 | 1.94 / 0.46, 1.59 / 1.19 | 1.38 / 0.31, 1.30 / 0.39 | 2.2 / 2.6 |

- **Gate acceptance** of the reference inliers against the filter's poses: 94-97 % at 3 px at the lags; 79-91 % at the
  returns (short baselines, near points).
- **Rounding samples**: the second sample (S4K2) gives the same numbers within 0.01-0.03 deg [measured, factory
  calibration, batch selection].

Limits [reading]:
- The batch is not ground truth.
- The extrinsics are the run's final values, applied to the whole recording (the run's history of them is not on disk).
- The filter's focal-length estimates (+0.13 px on cam0) were not applied.
- The test asks whether the matches disagree with the filter's poses. It does not measure what they would do inside the
  filter, jointly with its calibration states.

## Code: `srif/core_mr`

- **What it is.** A copy of core_gen (package `srif-mr`, binary `srif_mr`, own target `srif/target/mr`, deleted at the
  end). It was added as a workspace member; the shared `srif/Cargo.toml` and `Cargo.lock` gained that entry.
- **Switches.** All new switches are off by default: `LPALOG`, `PHWINFO`, `PHXBLUR`, `MR` (README section "Low light").
- **Bit identity.** Each frozen binary m0-m6 equals `build/srif_u6` bit for bit with the switches off. Checked on
  R_01_easy (300 frames, default profile and `PROFILE=none`) and sequence_2_11 (600 frames): trajectory, observation
  log and log lines. Results in `out/jobs/lp_bit.txt`, run by `lp_bitall.sh` (a copy of `sw_bit.sh`).
- **Logs leave the estimate unchanged.** With `LPALOG` and `PLSLOG` on, the full 4_11 and 2_11 trajectories equal the
  stored default runs.
- **Matcher on with an empty match file.** `MR=1` gives the same trajectory and observation log; only the MR log lines
  differ.
- **Unit tests** (all pass):
  - `hist::tests::anchor_px_rows`: a point anchored in a rig from its pixels. Stereo position, the information on the
    point, its coupling to the extrinsics, and the extrinsics columns against central differences.
  - `points::lp_tests::whitening_2x2`.
  - `photo::align::tests::xblur_aligns_without_bias`: 0.016 px of bias, against 0.127 px for the plain alignment.

| binary | content |
|---|---|
| m0 | plain copy |
| m1 | + alignment log |
| m2 | + matcher rigs |
| m3 | + 2 x 2 weights |
| m4 | + matcher rigs without photometric points, fallback to ordinary keyrig rules |
| m5 | + counts of gated matcher observations |
| m6 | + cross-blurred alignment |

## Weights (W0, W1) [measured]

- **W0** (`lp_w0.py` on the logs of a default run, every 5th frame, 731 k night observations): fit of
  resid^2 = a^2 + b^2 pred^2 over deciles of the sigma predicted from the alignment's gradient matrix.
  - Night: b 1.20 / 1.13 (noise from the gain / from the alignment's rms), floor a 0.18 / 0.16 px.
  - Day (2_11): b 1.24 / 0.88, floor 0.15 / 0.13 px.
  - Go.
- **W1** (`PHWINFO=1`, floor 0.165 px, slope 1.13): see the table above.
  - Under the uncapped weights the whitened residuals run 0.57 -> 1.21 across the deciles (6 of 10 within 1 +- 0.2).
    The residuals follow the weights.
  - The capped version is K apart from the top decile.
  - No go: no arm has flat residuals and a score not below K - 1.
- **W2 pre-check** (`lp_w2pre.py`, offline): the plan's noise test would reject 44 % of today's accepted alignments,
  almost all high-contrast ones. Not built.

## Blur (B1, B2) [measured]

- **B1** (`lp_b1.py`, `lp_b1k.py`).
  - (a): templates older than 3 frames are lost at 3.9-4.7 % whatever the blur of their frame.
  - (b): re-acquisitions per point held by keyrigs from frames above 4 px are 0.97-1.00, against 1.04-1.40 for
    sharper ones, and those keyrigs are thinned within ~7 frames.
  - (c): a sharp frame comes within 1 s for 87-92 % of night images.
  - No go for (a) and (b); (c) is used in the oracle's schedule.
- **B2** (`PHXBLUR=1`, `lp_b2.py`): on 3000 frames of 4_11 the loss rate falls in every blur class.

  | blur class | 0-0.5 px | 0.5-1 px | 1-2 px | 2-4 px | > 4 px |
  |---|---|---|---|---|---|
  | loss rate, K | 20.8 % | 24.2 % | 24.8 % | 28.3 % | 37.4 % |
  | loss rate, B2 | 18.9 % | 20.7 % | 20.1 % | 21.0 % | 26.5 % |
  | along-motion residual above 4 px | | | | | 0.368 -> 0.342 px |

  Full-length results: see Conclusions.

## Reduced oracle [measured]

- **Match files** (`lp_mrplan.py`, `lp_loma.sh`, `lp_mrfile.py`):
  - query frames: the first frame with predicted blur below 1.5 px after 20 frames, or at 30 frames;
  - candidates: former queries at least 8 s older, within 10 m and 75 deg in a previous run;
  - LoMa-B from the loop-closure session's binary (read only), TensorRT engine cache copied, then deleted;
  - about 6 min of GPU per recording; files `out/jobs/lp_mr/<seq>.mr`.
- **In the filter** (`MR=1`):
  - matcher rigs, without the frame's photometric points;
  - partners chosen with the filter's poses (5 m, 8 s, 60 deg);
  - the gates of plan 1.3 except the rotation-agreement fit;
  - points anchored in the rig from its pixels, stereo from the rig's LoMa stereo matches;
  - observations delivered at the query frame (delay 0).
- **Yield** on 4_11: 134 of 490 queries found a partner; 45 k observations over the recording.
- **Scores:** see the table. Gated share and residuals of matcher observations are counted from m5 on; the m4 runs do
  not have them.

## Not done, flagged

- W2, W3 and B3 (gated out).
- The matcher thread (step 2) and the oracle's delay arm (`MRDELAY` > 0).
- The oracle on the dark test set.
- A daytime W1 check (W1 failed at night).
- `RESTPH` for 4_2: it is a core_night switch, not in core_mr.
- The gain model of W0 by day: the day noise is extrapolated as 5 x sqrt(gain / 15), not measured.
- One score of LP0D2 on 2_11 was corrupted on the first try (the shared scoring directory; rescored: 94.8). Every
  score used here has the full pose count.
