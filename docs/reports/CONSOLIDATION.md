# Consolidation of the estimator copies: plan

Written 2026-11-27. **Status: started 2026-11-27 on the user's go.**

How it is run (three phases, so that nothing is removed before it is verified):

- **Phase A (done 2026-11-27):** the consolidated crate was built as `srif/core_one` next to the existing crates
  and verified against section 5: every check passed (`R/report/one_crate.md`; frozen binary
  `R/out/jobs/oc_bin/a2`). In parallel the log `R/report/tried.md` was written, `R/report/parked.md` brought up to
  date and the design overview `srif/docs/DESIGN.md` written.
- **Phase B (done 2026-11-27):** tag `srif-copies-2026-11-27` set and pushed; the old `core` and the four copies
  removed; `core_one` renamed to `core` (package and binary `srif`). The renamed build equals `srif_u6` with the
  switches off and the phase-A binary with each feature on, bit for bit; `srif/regress.sh full` passes. Frozen as
  `R/build/srif_u7`: the pure consolidation (`R/report/one_crate.md`, "Phase B").
- **Step B2 (user, 2026-11-27; done):** cross-blurred alignment made independent of the parasitic-light switch
  (before, `PHXBLUR=1` did nothing with `PLS=0`; the user's case is night, long exposure, parasitic-light model
  off); the run stops with a message when exposures are missing; the `aria_rgb` rig file reads the RGB calibration
  and records from the `.vrs` when no side files are given. Frozen as `R/build/srif_u8`; with the switches off it
  equals `srif_u6` (`R/report/one_crate.md`, "Step B2"). The run scripts' default binary
  (`srif/target/vrs/release/srif`) is rebuilt from this source in phase D.
- **Phase C:** the runs of section 6, plus (proposed) the two night training recordings with the parasitic-light
  model off and cross-blurred alignment on.
- **Phase D (user, 2026-11-27): the release**, section 8.

Paths: `srif/` is the Rust workspace; R = `experiments/msckf_curvature_cpp/causal/sliding_marg/real` (reports in
`R/report`, frozen binaries in `R/build` and `R/out/jobs/*_bin`).

## 1. Goal

One estimator crate, `srif/core`, in place of today's main crate and its four experiment copies. With every new
switch off it computes what today's default (`R/build/srif_u6`, plain `srif/run.sh`) computes, bit for bit. No
default changes during the consolidation; defaults are decided afterwards from the runs of section 6.

## 2. The four copies

Each is a full copy of the estimator crate, made so that one line of work could not disturb the main crate.

| copy | made from | what it added | last frozen binary |
|---|---|---|---|
| `srif/core_rgb` | `core` | the RGB camera as a rolling-shutter third camera | `R/out/jobs/rg_bin/v15` |
| `srif/core_gen` | `core_rgb` at v10 | the general rig (rig files, up to 8 cameras, one observation-time path) | `R/out/jobs/gen_bin/i5` |
| `srif/core_night` | `core` | start fix for sequence_4_2, blur weights, night matching variants | `R/out/jobs/nt_bin/v4` |
| `srif/core_mr` | `core_gen` | low-light plan: alignment log, cross-blurred alignment, information weights, matcher rigs | `R/out/jobs/lp_bin/m6` |

## 3. Decisions (user, 2026-11-27)

| item | decision |
|---|---|
| General rig (`core_gen`) | becomes the base of the main crate |
| RGB camera (`core_rgb`) | absorbed, ported from the **latest** build (v15), not from v10; off by default; the recommended setting ships as a profile |
| Cross-blurred alignment (`PHXBLUR`, `core_mr`) | ported as a switch, off by default |
| Alignment log (`LPALOG`, `core_mr`) | ported as a diagnostic switch |
| Matcher rigs and matcher observations (`MR`, `core_mr`) | ported as a switch, off by default; to be revisited (section 7) |
| Start fix for sequence_4_2 (`RESTPH`, `core_night`) | ported as a switch, off by default; validated on starts beyond sequence_4_2 |
| Everything else in the copies | documented, not ported: one log of what worked and what was tried and did not (section 5) |
| Git tag on the last commit that holds the four copies | yes |
| Test of the consolidated crate | with and without RGB (section 6) |
| Main branch | fast-forwarded only on the user's word |

Not ported (documented only): information weights (`PHWINFO`), blur weights (`NTBLUR*`, `RGBBLUR`), night matching
variants (`NTZ*`, `NTMED`, 7 x 7 patches), the noise measurement scripts (kept under `R/report`). (An earlier
version of this line also named a larger pyramid level: that was proposed and never run, see `R/report/tried.md`
item 23.)

## 4. Steps

1. **Base.** `core_mr` is already `core_gen` plus the low-light switches, so the new crate starts from `core_mr`
   and takes the name and package of `core` (package `srif`, binary `srif`, target `srif/target/vrs`).
2. **RGB from v15.** Diff `core_rgb` (v15) against the RGB code in the base (v10 state) and carry every change:
   - `RGBTEMAX` (RGB images above an exposure limit are skipped; 10 ms in the recommended setting);
   - `RGBDIAG`;
   - the fix for recordings where every RGB image is skipped;
   - the reader of the RGB records (`src/vrs_rgb.rs`), moved into the `srif/vrs` crate as new functions.
   - Left out: `RGBBLUR`.
   - New profile `srif/profiles/aria_rgb.env`: the Aria profile plus `RGB=1 RGBUSE=3 RGBTRY=100 RGBTEMAX=10`,
     calibration states with `r2t2i2`, offset -2.5 ms and readout 5 ms fixed, 10 Hz.
3. **Start fix.** Port `RESTPH` from `core_night` (photometric front end held until the inertial samples show
   motion after a start at rest).
4. **Remove from the base what is not kept:** `PHWINFO` and its parameters. The 2 x 2 whitening of an observation
   stays only if the matcher observations need it.
5. **Matcher rigs kept as they are** (`MR`, `MRSRC`, `MRN`, `MRPHPTS`, gates), with the known gaps listed in the
   README: zero delivery delay, no intrinsics columns and no parasitic-light shift on the rig side, not in the GPU
   paths.
6. **Documents.**
   - `R/report/tried.md`: the log of section 5.
   - `srif/core/README.md`: one section per feature, the switch table, the default stated once.
   - `PATHS.md`, `R/report/parked.md`, the figure legends that still call the previous default "current".
7. **Tag, then remove.** Tag `srif-copies-2026-11-27` on the last commit that holds the four copies (one commit
   holds all four, so one tag), pushed to the remote. Then remove `core_rgb`, `core_gen`, `core_night`, `core_mr` from
   the workspace and freeze the new binary as `R/build/srif_u7`.

## 5. Verification, before anything is removed

| check | against | recordings |
|---|---|---|
| all new switches off | `R/build/srif_u6`, bit for bit (trajectory, observation log, log lines) | R_01_easy 300 frames (default profile and `PROFILE=none`), sequence_2_11 600 frames, sequence_3_12, TUM-VI room1 |
| RGB on | `rg_bin/v15` | sequence_1_19, a night recording (all RGB images skipped) |
| general rig | `gen_bin/i5` | rig `aria`, `aria_rgb`, `tumvi`, `sim_c4` |
| cross-blurred alignment on | `lp_bin/m6` | sequence_4_11 |
| matcher rigs on | `lp_bin/m6` | sequence_4_11 with its match file |
| start fix on | `nt_bin/v4` | sequence_4_2, 390 poses and full length |
| everything on together | runs to the end, no error | a day recording, a night recording, sequence_4_2 |

- Where bit identity is impossible because the base differs (the start fix and RGB v15 come from other bases), the
  difference must be at rounding level and explained; otherwise it is reported as a finding.
- Unit tests pass; the single-precision and CUDA builds compile; `srif/regress.sh` (46 checks) passes with no
  reference re-recorded.
- **Start fix on other starts:** the start test (191 starts) with the fix off and on, every start at rest that
  changes listed one by one; the at-rest starts of sets 1, 3 and 4.

## 6. Runs after the consolidation

1. **Training set, with and without RGB** (decided). Two configurations side by side, two rounding samples each,
   official score:
   - the consolidated default (no RGB);
   - the same with the RGB profile (RGB switches itself off on images above 10 ms exposure, so effectively off at
     night).
   - Recordings on disk: R_11_5cp, R_12_10cp, R_13_15cp, sequence_1_19, 1_20, 2_11, 2_12, 3_17, 3_18, 4_10, 4_11.
   - Reported per recording with SLAM Dunk batch, SLAM Dunk's filter and our best earlier score.
2. **Start fix**: its training column, with the starts at rest of section 5 (decided).
3. **Cross-blurred alignment**, alone and with the start fix, to decide the default (proposed, not yet confirmed).

## 7. The matcher rigs: what is kept and why

The only way the filter has to take a correspondence it did not track itself ("this pixel in a frame 13 s ago and
this pixel now are the same scene point").

- **Matcher rig:** a chosen frame is forced to be a keyframe and retained as a historical rig (6 dense columns).
- **Point from a pixel:** a point anchored in that rig, depth from the rig's stereo match where there is one.
- **Matcher observation:** the matching pixel of the current frame, an ordinary observation with its own noise
  (0.9 px) and a gate against the prediction.
- **Input:** a match file per recording; nothing in the code is specific to the matcher that wrote it.

Last tried 2026-11-27 (`R/report/low_light_execution.md`): LoMa matches, return pairs only, delivered with no
delay. Night +2.7 (inside the spread; a control with rigs and no matches scored +1.2), day -2.5 and -4.9. Not
tried: chain pairs in the filter, other sources of matches (SLAM Dunk's SIFT tracks), a delivery delay, the rig-side
intrinsics columns and parasitic-light shift, the dark test recordings.

**To be revisited after the consolidation.** The full summary of the experiment, why it is a no go so far and the
ordered list of what was not tried is in `R/report/parked.md`, section B2; it is carried into `R/report/tried.md`
when that log is written.

## 8. The release (user, 2026-11-27)

`srif/` as self-contained as possible. Three requirements:

1. **Easy to run on TUM-VI and LaMAria recordings.** Today the run scripts leave `srif/` for: the tracks script
   (`R/tools/srif_tracks.sh`), the memory guard (`R/tools/memguard.sh`), the TUM-VI calibration files
   (`R/data/tumvi/<seq>_kb.txt`), the tracks files (`R/data/...`), the outputs (`R/out/srif`), the preparation of a
   LaMAria recording (`R/tools/lamaria_vrs.py`, Python with projectaria_tools) and the official scorer
   (`R/tools/lamaria_score.py` with the benchmark's own environment). To do after phase B: these move into `srif/`
   (or are replaced), data and output locations become arguments with the present ones as defaults, one
   quick-start page.
2. **The research log:** `R/report/tried.md` with, on top, the parked ideas to try later (`R/report/parked.md`),
   moved or linked under `srif/docs`.
3. **A design overview with pointers into the code:** `srif/docs/DESIGN.md` (being written during phase A).

Decisions (user, 2026-11-27):

- `srif/` itself is the release folder.
- No dependency on projectaria_tools: everything a LaMAria run needs from the `.vrs` (inertial samples with the
  factory calibration applied, camera calibration, image stamps, exposure records) is read by the `srif-vrs` crate.
  Work package D1, started during phase A: a `srif-vrs` command that writes what `R/tools/lamaria_vrs.py
  --no-images` writes, checked file by file against the Python output and by an estimator run.
- The official scorer stays external. The README documents how to download it, run it on our trajectories and
  evaluate against the control points of the training set.
- Ready-to-run evaluations in the README, with helper scripts that download TUM-VI / LaMAria data and run the
  filter with the right setup (device profile, factory calibration settings bundled). Work package D2, after phase B:
  the run scripts made self-contained (tracks, memory guard, TUM-VI calibration, data and output roots as settings),
  the download-and-run helpers, the quick start, the log and the parked list under `srif/docs`, tested from an empty
  data directory on one TUM-VI sequence and one LaMAria training recording.
- The reports that the design overview and the log cite are included under `srif/docs`, with their figures.
- Found while reviewing the design overview, to fix in D2: `srif/regress.sh` does not test today's default (its
  reference configuration has no start alignment and no Aria profile): checks of the default are added. Rig files
  are found through a path fixed at build time: they are embedded in the binary or located by a setting.

## 9. Open points

- sequence_5_11 and 5_12 (training, never downloaded): in the rerun or not.
- Cross-blur set runs (section 6, item 3): to confirm.
- Who runs it: an Opus agent for the consolidation (engineering with bit checks), unless the user says otherwise.
