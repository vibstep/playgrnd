# The consolidated crate, phase A (`srif/core_one`, package `srif-one`, binary `srif_one`)

2026-11-27. `CONSOLIDATION.md` (worktree root) sections 3-5, phase A: the consolidated crate built and verified NEXT
TO the existing crates (nothing renamed, removed or frozen as `build/srif_u7`; that is phase B). Scripts
`out/jobs/oc_*`, frozen binaries `out/jobs/oc_bin/`, run outputs `out/one_crate/` (bit-check lines
`out/one_crate/oc_bit.txt`), status `report/one_crate/status.txt`. Marks: [meas] measured here. "Identical" below means: trajectory without the
wall-time column, observation log and log lines without times, compared with `cmp` / `diff` as `gen_bit.sh` and
`lp_bit.sh` did (`out/jobs/oc_bit.sh`).

## 1. Conclusions

1. **The crate exists and computes today's default bit for bit.** `srif/core_one` = `core_mr` (general rig + low-light
   switches) with PHWINFO removed, the RGB camera brought from its v10 state to v15, the start fix `RESTPH` of
   `core_night`, and the RGB reader moved into `srif/vrs`. With every new switch off the final binary
   `out/jobs/oc_bin/a2` equals `build/srif_u6` on all five recordings of section 5 (R_01_easy with the profile and
   with `PROFILE=none`, sequence_2_11 and sequence_3_12 600 frames, room1).
2. **Every feature reproduces the binary it comes from.** General rig = `gen_bin/i5` (three rig files and the
   simulation's four-camera rig), cross-blurred alignment = `lp_bin/m6`, matcher rigs (full length, 249 MB of
   observation log) = `lp_bin/m6`, start fix (390 poses and the full 16044 poses of sequence_4_2) = `nt_bin/v4`:
   identical, although RESTPH came from a `core` base and the base here is `core_gen`.
3. **RGB v15: identical except one explained rounding-level line.** Against `rg_bin/v15` with the recommended
   setting: the night recordings (sequence_4_10, where every RGB image is too long, and 4_11) identical; the day
   recording sequence_1_19 identical in observation log and all but the LAST trajectory line, which differs by
   1e-17 in one column, and one extra log line. Both are `core_gen`'s, not the port's: the last line is the known
   parasitic-light evaluation of the RGB observations at time 0 (`report/general_rig.md` 5.2; with `PLSALL=1` the
   trajectory is identical), the extra line is `core_gen`'s `TIMING:` counter of evaluations beyond the inertial
   samples (v15 has no such counter).
4. **The new profile `aria_rgb` (side data from the `.vrs`) gives the same run as v15 with the Python side files**:
   observation log identical, trajectory as in item 3, two more log lines ("RGBCAL / RGBCSV not set: made from
   <vrs>"). `srif-vrs rgb-side` writes the calibration text byte for byte and the records (columns 1-5) as the Python
   scripts did, on five recordings.
5. **Regression suite: REGRESS PASS (46 checks, mode full)**, every stored reference exact, through
   `out/jobs/oc_regress.sh` (regress.sh on `srif-one`: regress.sh has the package `srif` written in it and cannot be
   pointed at another binary without an edit). Unit tests 43 pass (f32: 39); the single-precision, CUDA and CUDA +
   single builds compile without warnings.
6. **Everything on together** (RGB profile, cross-blurred alignment, start fix, matcher rigs, alignment log,
   RGBDIAG) runs to the end on sequence_2_11 (day), sequence_4_11 (night) and sequence_4_2.
7. **One bug of mine found and fixed during the work** (binary a1): on the `.vrs` route the calibration of the RGB
   camera was read with the records' flag and the run stopped ("CAL: camera 2 has no model"). Fixed in a2; a1 and a2
   differ only on that route.
8. **PHWINFO is gone, with the 2 x 2 whitening**: the matcher observations do not use it (every one is made with a
   scalar weight, `k = 0`), so `Ob` is back to `core_gen`'s form.
9. **Start test with the fix off and on** (191 starts each, section 4): ran away / slow 0 / 0 in both; 20 starts at
   rest change (holds 0.2-4.3 s), no verdict changes; both tests are start by start identical to the night agent's
   runs of nt_bin/v2. Sets 1, 3, 4 on disk (36 recordings, first 100 frames): 10 starts change (1_1 1_2 1_5 1_6 1_13
   3_1 3_2 3_3 3_5, which the night agent's survey found too, and 4_2); 10 more start at rest and are released at once (identical).
10. **The frozen binary that passed everything: `out/jobs/oc_bin/a2`.** Wall time of the phase: about 1 h 25 min (14:03-15:26 UTC).

## 2. Verification (CONSOLIDATION.md section 5)

Final binary `out/jobs/oc_bin/a2` unless the line says a1 (a1 differs from a2 only in the flag of `timing.rs`
`cal_file`, which is read only on the `.vrs` side-data route). Script of every line: `out/jobs/oc_chk.sh <bin> <set>`
(sets named in brackets) calling `oc_bit.sh`; lines in `out/one_crate/oc_bit.txt`.

| check | against | recording, length | verdict | largest difference, cause |
|---|---|---|---|---|
| switches off, default profile [off] | build/srif_u6 | R_01_easy 300 | pass: identical (290 poses, obs log 6.7 MB, 29 log lines) | |
| switches off, `PROFILE=none` [off] | srif_u6 | R_01_easy 300 | pass: identical (14 log lines) | |
| switches off [off] | srif_u6 | sequence_2_11 600 | pass: identical (590 poses, 13.7 MB) | |
| switches off [off] | srif_u6 | sequence_3_12 600 | pass: identical (555 poses, 64 log lines) | |
| switches off [off] | srif_u6 | room1 300 (TUM-VI) | pass: identical | |
| RGB on, recommended setting, side files [rgb] | rg_bin/v15 | sequence_1_19 600 | differs, explained | obs log identical (25.3 MB); last trajectory line 1e-17 in one column (positions and quaternions 0); +1 log line `TIMING:` (both from core_gen, item 3) |
| the same, `PLSALL=1` [rgb] | v15 | sequence_1_19 600 | pass for the trajectory and obs log; +1 log line (`TIMING:`) | confirms the cause of the last line |
| RGB on [rgb] | v15 | sequence_4_10 600 (night, every RGB image too long: "600 images with a longer exposure not used", the camera configured without observations) | pass: identical | |
| RGB on [rgb] | v15 | sequence_4_11 600 (night, 599 of 600 images too long) | pass: identical | |
| RGB, profile `aria_rgb` (.vrs side data) on a2, side files on v15 [rgbp] | v15 | sequence_1_19 600 | differs, explained | as the file route, +2 log lines "RGB: RGBCAL / RGBCSV not set: made from <vrs>" |
| the same [rgbp] | v15 | sequence_4_10 600 | pass in trajectory and obs log; +2 log lines (made from) | |
| RGBDIAG=1 [rgbp] | v15 | sequence_1_19 600 | the `RGB DIAG:` line identical; the two differences of the RGB run | |
| `srif-vrs rgb-side` (`oc_side.sh`) | the Python side files of out/jobs/rg_cal, rg_data | 1_19, 2_11, R_12_10cp, 4_10, 3_17 | pass: calibration byte for byte, records columns 1-5 identical | 0.3-4.6 s per recording |
| general rig, `RIG=aria` [rig] | gen_bin/i5 | R_01_easy 300 | pass: identical | |
| general rig, `RIG=tumvi` [rig] | i5 | room1 300 | pass: identical | |
| general rig, `RIG=aria_rgb` (core_rgb's v10 RGB run) [rig] | i5 | sequence_2_11 600 | pass: identical (25.1 MB) | |
| general rig, `RIG=sim_c4` and three other simulated rigs (`oc_sim.sh` `oc_simA.list`, 6 seeds) | i5 | simulation | pass: identical on all 6 seeds of each (every line but the times and the RIG line, which names the crate's directory; the sim / simcal result lines included) | `out/jobs/oc_simcmp.sh`, `out/one_crate/oc_sim.txt` (last block) |
| cross-blurred alignment `PHXBLUR=1` [xb] | lp_bin/m6 | sequence_4_11 3000 | pass: identical (2990 poses, 61.9 MB) | |
| matcher rigs `MR=1`, `lp_mr/sequence_4_11.mr` [mr] | m6 | sequence_4_11 full length | pass: identical (11258 poses, 249 MB, 87 log lines; 45489 matcher observations as in lp_status) | |
| start fix `RESTPH=1` [rp] | nt_bin/v4 | sequence_4_2 400 frames (390 poses) | pass: identical (held 1.5 s) | |
| start fix `RESTPH=1` [rp] | v4 | sequence_4_2 full length (no obs log) | pass: identical (16044 poses, 110 log lines) | |
| everything on together (`oc_allon.sh`) | runs to the end | sequence_2_11 full | pass: exit 0, 11861 poses, ATE se3 0.441 m, RPE 5 s 0.066 m | |
| everything on together | runs to the end | sequence_4_11 full | pass: exit 0, 11258 poses, ATE se3 0.623 m (11187 RGB images skipped by RGBTEMAX) | |
| everything on together (empty match file) | runs to the end | sequence_4_2 full | pass: exit 0, 16044 poses (no reference on disk) | |
| unit tests (`oc_build.sh t1`, OCMD=test) | | | pass: 43, 1 ignored (obs4 model4_time, as before) | the removed test: `lp_tests::whitening_2x2` |
| builds f32, cuda, cuda + f32 (in `oc_regress.sh`) | | | pass, no warning | |
| `oc_regress.sh full` (= srif/regress.sh on srif-one, stored references, REGEN refused) | srif/regress/*.ref | | pass: REGRESS PASS (46 checks), all stored comparisons exact | `out/one_crate/oc_regress_full.out` |
| final re-run of off, rig, rgb, xb on a2 (`oc_final.sh a2`) | as above | as above | pass: the same verdicts as a1, line for line (lines `[... vs a2]` of oc_bit.txt) | |
| general rig with `CAM2_CAL=vrs:rgb CAM2_RECORDS=vrs:rgb` [rigvrs] | a2 with the side files | sequence_1_19 600, `RIG=aria_rgb` | pass: trajectory and obs log identical; +2 log lines (made from) | |
| start test, RESTPH off and on (`oc_st.sh`) | the night agent's runs of nt_bin/v2 (STNTAo, STNTAr) | 191 starts each | pass: 191 of 191 identical in each (`oc_stcross.py`) | section 4 |

## 3. What was ported from where

| what | from | into srif/core_one | how |
|---|---|---|---|
| base | srif/core_mr (= core_gen + LPALOG + PHWINFO + PHXBLUR + MR) | everything | `cp -r`; Cargo.toml package `srif-one`, binary `srif_one`; srif/Cargo.toml member `core_one` |
| PHWINFO removed | core_mr | `points.rs` (Ob fields `k`, `d`; `impl Ob` wv / wm / unw / set_whitening; `DIR_ON`, `set_dir_on`, `dir_on`; test `lp_tests::whitening_2x2`), `linearize.rs` (two `use4` conditions, the `-sw W Gz` branch), `slide.rs`, `hist.rs`, `pls.rs`, `optimize.rs`, `timing.rs` (the k != 0 branches), `photo/mod.rs` (`Opts::winfo w_a w_b w_sc w_cap w_smax`, PHWINFO PHWA PHWB PHWSC PHWCAP PHWSMAX), `photo/track.rs` (`View::info_w`, its three calls), every `Ob { .. }` literal | `out/jobs/oc_rmwinfo.py`, `oc_rmwinfo2.py`: each hunk back to core_gen's text (= what k = 0 computed). Result: points.rs, linearize.rs, pls.rs, io.rs, sim.rs, histsim.rs, photo/fe_gpu.rs are core_gen's files again |
| RGB v11..v15 | core_rgb (rsc.rs, photo/mod.rs, lib.rs, vrs_rgb.rs) | `rig.rs` (`CamCfg::temax`, `diag`; `CAM<k>_TEMAX` / `RGBTEMAX`, `CAM<k>_DIAG` / `RGBDIAG`; `vrs_side`, `VRS_RGB`), `timing.rs` (`CamT` DIAG fields, `DIAG_B`, `rs_count` / `rs_done` statistics and line, `side_text`, `cal_file`, `pre_setup`, `read_records`, the TEMAX branch and the all-too-long case in `setup`), `photo/mod.rs` (`blur_px`, `w_plain` of each auxiliary camera) | `out/jobs/oc_rgb15.py` + two edits; RGBSTEP was there (`CAM2_STEP`); left out: RGBBLUR, RGBBLURM, RGBBLURL (`View::rgb_wt`), `RsView::te` (used only by RGBBLUR) |
| RGB reader | core_rgb/src/vrs_rgb.rs, examples/vrs_rgb.rs | srif/vrs/src/rgb.rs (module `srif_vrs::rgb`, functions unchanged), srif/vrs/src/main.rs `rgb-side` | `out/jobs/oc_vrsrgb.py` (head comment, `use crate::`) |
| RESTPH | core_night start.rs, brk.rs, optimize.rs | `start.rs` (`rest_hold_on`, `rest_hold_step`, the three calls), `brk.rs` (`rest_ph`, `rest_t`), `optimize.rs` (the hold before `photo_track`) | by hand, the code of core_night unchanged (doc comment moved off via_fallback's) |
| profile | rg2 runs (rg2_s1g.sh, rg2_e5/e7.list gTT) | srif/profiles/aria_rgb.env | aria.env + CAL r2t2i2 + RGB=1 RGBUSE=3 RGBTRY=100 RGBTEMAX=10 RGBTD=-2.5 RGBRO=5 VRS=1 |

Files of srif/core_one that differ from core_mr: Cargo.toml, README.md, brk.rs, hist.rs, histsim.rs, io.rs,
linearize.rs, mr.rs, optimize.rs, photo/fe_gpu.rs, photo/mod.rs, photo/track.rs, pls.rs, points.rs, rig.rs, sim.rs,
slide.rs, start.rs, timing.rs (most only by the Ob literals). Outside the crate: srif/Cargo.toml (member), srif/vrs
(rgb.rs, lib.rs, main.rs), srif/profiles/aria_rgb.env; Cargo.lock gets the new package when cargo runs.
README: srif/core_one/README.md, written new (the default once, one switch table, one section per feature, the
matcher rigs' known gaps); the history sections of the copies' READMEs are not carried.

## 4. The start fix on other starts

**Start test** (`out/jobs/oc_st.sh Ao a2 PROF=aria VIARULE=2` and `oc_st.sh Ar a2 PROF=aria VIARULE=2 RESTPH=1`: the
191 starts of `tools/starttest.sh`, 230 frames, Aria profile on LaMAria, start rule 2; tables
`out/one_crate/oc_res_Ao.txt`, `oc_res_Ar.txt`, per start `oc_rows_Ao.txt`, `oc_rows_Ar.txt`, comparison
`oc_stsame_AoAr.txt` by `out/jobs/oc_stsame.py`, table below by `oc_sttab.py`). [meas]

- Ran away: 0 without the fix, 0 with it (no verdict changes).
- 50 starts begin at rest; 30 of them are released at the first frame (identical runs), 20 are held 0.2-4.3 s and
  change. 171 of 191 starts are identical. Every changed start is a start at rest with a hold.
- Both tests are start by start identical to the night agent's runs of `nt_bin/v2` (`STNTAo`, `STNTAr`,
  `out/jobs/oc_stcross.py`: 191 of 191 each), so the port reproduces core_night's RESTPH on every start.
- Of the 20: no verdict changes; the displacement error at 20 s gets worse by 0.05 m or more on M049 (0.49 -> 0.77
  m) and M054 (0.04 -> 0.09), better on M038 (0.17 -> 0.07) and M045 (0.25 -> 0.16); the rest within 0.02 m.
  RESTPH also acts on TUM-VI (U00, U01, M126, M130: holds 0.2-2.8 s, no visible change in the errors).

| start | recording | kind | hold (s) | verdict off / on | tconv (s) off / on | v err 20 s (m/s) | tilt 20 s (deg) | displ. 5 s (m) | displ. 20 s (m) |
|---|---|---|---|---|---|---|---|---|---|
| T02 | R_03_easy | true | 0.9 | ok / ok | 6.4 / 6.3 | 0.01 / 0.01 | 0.04 / 0.04 | 0.01 / 0.01 | 0.02 / 0.02 |
| T05 | R_06_medium | true | 0.2 | ok / ok | 1.5 / 1.5 | 0.03 / 0.03 | 0.09 / 0.08 | 0.01 / 0.01 | 0.01 / 0.01 |
| U00 | room1 | true | 2.8 | ok / ok | 0.0 / 0.0 | 0.01 / 0.01 | - / - | 0.00 / 0.00 | 0.00 / 0.00 |
| U01 | corridor1 | true | 0.2 | ok / ok | 0.0 / 0.0 | 0.01 / 0.01 | - / - | 0.00 / 0.00 | 0.00 / 0.00 |
| M030 | R_11_5cp | stand | 0.2 | ok / ok | 1.3 / 1.3 | 0.00 / 0.00 | 0.03 / 0.02 | 0.05 / 0.05 | 0.07 / 0.07 |
| M031 | R_12_10cp | stand | 2.6 | ok / ok | 3.3 / 0.0 | 0.00 / 0.00 | 0.06 / 0.05 | 0.02 / 0.02 | 0.06 / 0.06 |
| M034 | sequence_1_20 | stand | 0.5 | ok / ok | 0.0 / 0.0 | 0.01 / 0.01 | 0.10 / 0.09 | 0.01 / 0.01 | 0.23 / 0.25 |
| M038 | sequence_4_10 | stand | 0.5 | ok / ok | 3.5 / 1.8 | 0.00 / 0.01 | 0.03 / 0.07 | 0.21 / 0.09 | 0.17 / 0.07 |
| M039 | sequence_4_11 | stand | 0.3 | ok / ok | 2.1 / 2.0 | 0.00 / 0.00 | 0.01 / 0.01 | 0.09 / 0.10 | 0.09 / 0.09 |
| M040 | sequence_1_20 | stand | 3.4 | ok / ok | 4.0 / 4.1 | 0.00 / 0.00 | 0.04 / 0.05 | 0.02 / 0.02 | 0.03 / 0.03 |
| M045 | sequence_3_17 | stand | 0.4 | ok / ok | 2.3 / 1.9 | 0.03 / 0.03 | 0.16 / 0.09 | 0.04 / 0.04 | 0.25 / 0.16 |
| M049 | R_12_10cp | stand | 0.4 | ok / ok | 7.3 / 7.9 | 0.00 / 0.01 | 0.02 / 0.03 | 0.54 / 0.81 | 0.49 / 0.77 |
| M050 | R_13_15cp | stand | 0.3 | ok / ok | 5.7 / 5.8 | 0.00 / 0.00 | 0.06 / 0.06 | 0.02 / 0.02 | 0.02 / 0.02 |
| M053 | R_12_10cp | stand | 1.3 | ok / ok | 1.6 / 1.7 | 0.00 / 0.00 | 0.08 / 0.07 | 0.05 / 0.05 | 0.06 / 0.06 |
| M054 | R_13_15cp | stand | 4.3 | ok / ok | 5.9 / 6.0 | 0.00 / 0.01 | 0.06 / 0.09 | 0.02 / 0.10 | 0.04 / 0.09 |
| M057 | R_13_15cp | stand | 0.4 | ok / ok | 0.0 / 0.0 | 0.00 / 0.00 | 0.03 / 0.03 | 0.02 / 0.02 | 0.02 / 0.02 |
| M058 | R_12_10cp | stand | 0.9 | ok / ok | 2.6 / 2.8 | 0.00 / 0.00 | 0.02 / 0.02 | 0.03 / 0.03 | 0.01 / 0.01 |
| M059 | R_13_15cp | stand | 1.9 | ok / ok | 13.8 / 13.8 | 0.03 / 0.03 | 0.23 / 0.23 | 0.02 / 0.02 | 0.02 / 0.02 |
| M126 | corridor1 | stand | 0.2 | ok / ok | 0.0 / 0.0 | 0.00 / 0.01 | 0.01 / 0.02 | 0.02 / 0.02 | 0.02 / 0.02 |
| M130 | outdoors4 | stand | 0.6 | ok / ok | 0.0 / 0.0 | 0.01 / 0.01 | 0.01 / 0.02 | 0.01 / 0.01 | 0.03 / 0.03 |

**At-rest starts of sets 1, 3, 4 on disk** (`out/jobs/oc_rest.sh a2 100 <recordings>`: the first 100 frames with
the fix off and on, default profile; `out/one_crate/oc_rest_100.txt`; set-4 tracks through `oc_mktrk.sh`). [meas]
36 recordings (set 1: 1_1 .. 1_18; set 3: 3_1 3_2 3_3 3_4 3_5 3_8 3_9 3_11 3_12 3_17 3_18; set 4: 4_2 4_3 4_5 4_6 4_7
4_10 4_11; not on disk: 3_6 3_7 3_10 3_13 .. 3_16, 4_1 4_4 4_8 4_9).

| | recordings |
|---|---|
| not a start at rest (identical) | 1_3 1_4 1_7 1_8 1_9 1_15 1_16 1_17 3_8 3_11 3_12 3_18 4_3 4_5 4_6 4_10 |
| at rest, released at the first frame (0.1 s; identical) | 1_10 1_11 1_12 1_14 1_18 3_4 3_9 3_17 4_7 4_11 |
| at rest, held, trajectory changes from the second pose | 1_1 (0.3 s; largest position difference over the 9 s 6 mm), 1_2 (0.4 s; 3 mm), 1_5 (0.5 s; 62 mm), 1_6 (0.4 s; 2 mm), 1_13 (0.4 s; 65 mm), 3_1 (0.6 s; 9 mm), 3_2 (0.5 s; 9 mm), 3_3 (0.8 s; 11 mm), 3_5 (0.3 s; 8 mm), 4_2 (1.5 s; 4.0 m: the run without the fix leaves the track) |

The same split as the night agent's survey with 60 frames (nt_status.txt, 16:20 block), which also named 1_13 1_1 1_2
1_5 1_6 3_1 3_2 3_3 3_5 as the changed ones. Their full-length runs with and without the fix are section 6
item 2 of the plan (after the consolidation); not run here.

## 5. Flagged

1. **The extra `TIMING:` log line against v15 and its counter.** core_gen prints `TIMING: ... evaluations beyond the
   inertial samples (the end sample held) N` whenever N > 0; on RGB runs of a fixed number of frames N counts the
   evaluations at the last frame, which has no samples after its stamp. It is a diagnostic of the base (v15 has no
   such counter) and the only log-line difference of the RGB checks besides the "made from" lines. The counter also
   counts the extra evaluations of RGBDIAG (3277 without, 3630 with it on the same run): a diagnostic changes a
   diagnostic counter, nothing else.
2. **The last trajectory line of RGB runs differs from core_rgb by rounding** (1e-17 here, 1e-10 m in the gen agent's
   check): the parasitic-light shift that core_rgb applied to the RGB observations at time 0 (general_rig.md 5.2).
   `PLSALL=1` restores it. Kept as it is in core_gen (only the cameras of the model get the shift).
3. **A bug of mine, fixed before the final binary**: a1 read the RGB calibration from the `.vrs` with the records'
   flag (`timing.rs` `cal_file`), so the profile route stopped with "CAL: camera 2 has no model". a2 fixes it; the
   profile-route checks are a2's; the other a1 checks were re-run on a2 (`oc_final.sh a2`).
4. **`RIG=aria_rgb` still needs RGBCAL / RGBCSV files**: the rig file sets `CAM2_CAL=$RGBCAL`, `CAM2_RECORDS=$RGBCSV`,
   and an empty value is not the legacy fallback. Giving `CAM2_CAL=vrs:rgb CAM2_RECORDS=vrs:rgb` with the rig (new
   values of this crate) works: on sequence_1_19 600 frames the same trajectory and observation log as the rig with
   the side files, +2 log lines ("RGB: calibration / records made from <vrs>"; check `rigvrs` of oc_bit.txt). The rig
   files were left as they are, so that the rig check against i5 is the same check.
5. **PHXBLUR acts only where the parasitic-light model is on for the front end** (`PLS` with `PLSFE=1`: the smear
   kernels come from its per-frame data); without it the switch silently does nothing. That is core_mr's behaviour,
   unchanged; now stated in the README.
6. **RESTPH also acts on TUM-VI** (four of the 191 starts held 0.2-2.8 s) and on 10 of 36 set recordings (9 held
   0.3-0.8 s, 4_2 1.5 s). Whether that is wanted is section 6 item 2 of the plan.
7. **RGBDIAG is now per camera** (`CAM<k>_DIAG`, line `<name> DIAG:`); for the RGB camera the line is v15's, word
   for word. `RsView::te` of v15 was not ported: only RGBBLUR (left out) used it.
8. **Matcher rigs, known gaps** (README): zero delivery delay, no intrinsics columns and no parasitic-light shift on the
   rig side, not in the GPU paths, matcher observations logged as kind 1.
9. **Not done here**: phase B (rename to `srif/core`, remove the copies, tag, freeze `build/srif_u7`, PATHS.md,
   parked.md, tried.md, figure legends); the full-length runs of the changed set starts (plan section 6).
10. Files outside the crate that phase A touched: `srif/Cargo.toml` (member, one comment line), `srif/vrs` (new
    module `rgb`, subcommand `rgb-side`: existing functions unchanged), `srif/profiles/aria_rgb.env` (new),
    `Cargo.lock` (by cargo). Data side: links `data/lamaria/sequence_4_{2,3,5,6,7}ocT2.txt` to the night agent's
    decompressed set-4 tracks (`out/jobs/nt/trk`), used with `TRKV=ocT`.

## Phase B (2026-11-27 15:30-16:00 UTC): the rename, the checks on the renamed build, `build/srif_u7`

**Renamed** (by the coordinator, in git): `srif/core_one` -> `srif/core`, package and binary `srif`; the old `srif/core`
and the copies `core_rgb`, `core_gen`, `core_night`, `core_mr` removed (in git under the tag `srif-copies-2026-11-27`);
workspace members `core models eval track gpu vrs`.

**Names and stale text (mine; comments and documents only).**
- Rust comments of `srif/core/src` (`out/jobs/oc_comments.py`, 126 lines in 29 files; its guard: the code lines with
  the comments removed are the same sequence before and after, a line with a string quote in its code part compared
  whole; plus `sim.rs` and `timing.rs` line 42 by hand): the provenance labels of the copies dropped (`(srif-mr, ...)`,
  `(srif-init, ...)`, `(srif-start, ...)`, `(core_pre, ...)`, `(core_earth, ...)`); "core_rgb's X" -> "X" or "RGB=1:
  X"; `rsc.rs` -> `timing.rs` (img.rs, linearize.rs, sim.rs, timing.rs head and line 42); `photo/reacq.rs` ->
  `photo/track.rs` (hist.rs); rig.rs `srif/core_gen/rigs` -> `<crate dir>/rigs`; histsim.rs `srif_hist spin` ->
  `srif spin`; the heads of pls.rs and start.rs ("computes what `core` computes"). **hist.rs head**: it described the
  marginal-covariance anchoring (HISTANCH=2) as the anchoring; the code's default is `HISTANCH=1`
  (`env("HISTANCH", 1.0)`; `hist_anchor_all` calls `hist_anchor_k` in mode 1). The comment now says that the default
  rebuilds each point from the keyframe's stored observations (`Fr::kobs`), with rows on the point and (HISTCALC=1)
  the camera calibration, and names HISTANCH=2 and 0 as kept for the record (HISTMOVE: HISTANCH=2 only). No log
  string changed.
- Rig files' comments (`aria.rig`, `aria_rgb.rig`, `sim_c4.rig`), `src/pre/CHANGES.md` (one dated line), the header
  comments of `srif/core/Cargo.toml` and `srif/Cargo.toml`, `srif/core/README.md` (title, provenance, the build and
  run lines of the default build, the `srif` command lines, `srif_u7` = `srif_u6` with the switches off, the
  regression suite), `srif/profiles/aria_rgb.env` comment (needs `srif_u7`), `srif/vrs/src/rgb.rs` (the one line that
  named `srif/core_one`), `srif/docs/DESIGN.md` section 16 "Building" row (it gave a build without `TARGET=vrs`, which
  does not put the binary where run.sh looks), `PATHS.md` (date, two `core_pls` paths, a new section 7: crates,
  default binaries, `srif_u7`, the tag, profiles, one_crate.md, tried.md, DESIGN.md).
- gpu / track READMEs and the scripts of `srif/`: nothing stale found.

**Build** (`out/jobs/oc_buildb.sh b1`): `TARGET=vrs srif/build.sh build --release -p srif -p srif-track -p srif-vrs
--features srif/vrs,srif-track/vrs` (what `srif/run.sh` and `tools/srif_tracks.sh` take: `srif/target/vrs/release/`),
no warning; frozen `out/jobs/oc_bin/b1` (+ `b1_track`, `b1_vrs`).

**Verification on b1** [meas] (`out/one_crate/oc_bit.txt`, lines `[... vs b1]`):

| check | against | recording, length | verdict |
|---|---|---|---|
| switches off, default profile / `PROFILE=none` (`oc_chk.sh b1 off`) | build/srif_u6 | R_01_easy 300 | identical / identical |
| switches off | srif_u6 | sequence_2_11 600, sequence_3_12 600, room1 300 | identical (trajectory, obs log, log lines) |
| `PROFILE=aria_rgb` (`oc_chkb.sh b1 rgbp`) | oc_bin/a2 | sequence_1_19 600, sequence_4_10 600 | identical (57 / 42 log lines, the "made from" lines included) |
| `PHXBLUR=1` [xb] | a2 | sequence_4_11 3000 | identical |
| `MR=1`, lp_mr/sequence_4_11.mr [mr] | a2 | sequence_4_11 3000 (127 query frames, 11281 matcher observations) | identical |
| `RESTPH=1` [rp] | a2 | sequence_4_2 400 | identical |
| rig files by path [rig] (`RIG=srif/core/rigs/<name>.rig`: a2 looks for its rigs in the removed srif/core_one/rigs) | a2 | aria R_01_easy 300, tumvi room1 300, aria_rgb sequence_2_11 600 | identical |
| simulated rigs (`oc_sim.sh` + `oc_simcmp.sh`, `oc_simB.list`, 6 seeds) | a2 | sim_c4 rig file, c4_mix, c3_mix, rgb_leg | identical on every seed |
| `srif/regress.sh full` (the real script, package `srif`; `out/one_crate/regress_full_phaseB.out`) | srif/regress/*.ref | | REGRESS PASS (46 checks), all stored comparisons exact; `srif/regress/` unchanged in git |
| unit tests (in regress) | | | estimator 43, f32 39, models 16, eval 6, track 8, gpu 12, gpu-f32 12: pass |
| builds f32, cuda, cuda + f32 (in regress) | | | compile, no warning |

**Frozen:** `build/srif_u7` = `out/jobs/oc_bin/b1` = `srif/target/vrs/release/srif` (cmp). `srif_u6` and every older
frozen binary kept; no default of run.sh or the profiles changed.

**Removed from disk** (`srif/target`, listed with `out/jobs/oc_targets.sh`; 25 GB free after):

| directory | what it was | |
|---|---|---|
| `one` (0.5 GB), `onereg` (1.8 GB), `oc_regress_out` | phase A: the srif-one builds, oc_regress.sh's builds and outputs | removed |
| `hk` (0.5 GB) | `srif_hist` (core_hist) | removed |
| `nt` (0.3 GB) | `srif_night` (core_night) | removed |
| `pre` (0.5 GB), `pre32` (0.3 GB) | `srif_pre` (core_pre) | removed |
| `sx` (0.3 GB) | `srif_start` (core_start) | removed |
| `vrs`, `track`, `eval` | the default builds | kept |
| `regress`, `regress32`, `regresscu`, `regresscu32`, `regresstrk`, `regress_out` | srif/regress.sh's own (used above) | kept |
| `core` (1.1 GB, package `srif`, last built 2026-11-23) | a build with `TARGET=core`, probably of the old srif/core; same package name as today's crate, builder not certain | kept |
| `models`, `cuda_notk` | tests of srif-models; srif-gpu without a toolkit | kept |
| `vp` | the other agent's | not touched |

**Flagged (phase B).**
1. `srif/vrs/src/lib.rs` line 11 and `srif/vrs/src/rgb.rs` line 5 still name `srif/core_rgb` (where `rgb.rs` came
   from): left, as instructed (srif/vrs is the other agent's). Suggested text: "(moved here from the RGB copy, in git
   under the tag srif-copies-2026-11-27)".
2. `srif/docs/DESIGN.md` line 424 still says the head of hist.rs describes HISTANCH=2 and names photo/reacq.rs: true
   before this phase, fixed now; I changed only section 16 of DESIGN.md.
3. b1 / srif_u7 were linked with the srif-vrs source of 15:32 UTC, which held the other agent's unfinished
   `src/prep.rs`; every check above passed with it. `srif/target/vrs/release/srif-track` and `srif-vrs` were rebuilt
   by the same command (frozen as `oc_bin/b1_track`, `b1_vrs`); the tracker's output was not checked.
4. `target/core` kept (table): remove it if it was the old core's.

## Step B2 (2026-11-27, after phase B): the cross-blurred alignment without the row-time model; the aria_rgb rig

On top of `srif_u7`, with its own binaries `out/jobs/oc_bin/c1` (built, superseded before any run: no counter) and
**`c2`** (built into `srif/target/b2`, so that `srif/target/vrs` keeps `srif_u7`'s binary for the run scripts).
Scripts `out/jobs/oc_b2.py` (the code changes), `oc_buildc.sh`, `oc_chkc.sh`, `oc_chkrig.sh`, `oc_xbcount.sh`.

**What was wrong.** The smear segments of `PHXBLUR` came from `View::sh` (`pls.rs` `FrSh`), which `Win::pls_frsh` gives
only when the parasitic-light model is on for the front end (`p.on && p.fe && ...`): with `PLS=0` (or `PLSFE=0`) the
switch silently did nothing. The segment needs only the frame's rotation rate (gyroscope line less the bias, the
gyroscope matrix applied) and the exposure.

**What I chose, and why.**
- The two inputs are their own type, `pls.rs` `XbSh { om, te }`, and `View` has its own field `xs: Option<XbSh>`
  (set only with `PHXBLUR=1`, by `Win::xb_frsh`) that `View::smear` reads. `View::sh` (everything that is the row-time
  model: shifted predictions, row times, image speeds) is untouched and stays None without PLS. So nothing of the
  row-time model can act through the smear path, and the smear path cannot be switched off by a PLS switch.
- `Win::xb_frsh`: with the row-time model set up (`Pls::on`), its exposures and gyroscope line (`te_of`, `rate`: the
  numbers `FrSh` held, so the default path computes what it did); else the data loaded for PHXBLUR alone,
  `Pls::xb: XbData` (exposures of cameras 0 and 1 matched to the frames as `pls::setup` does, and `rates`' gyroscope
  line), filled by `xb_setup`, which `pls::setup` calls when no PLS switch is set. `Pls::on` stays false there: no
  shift of observations, no shifted prediction, no PLS log line. The rate is one function for both
  (`pls::rate_at`; `Pls::rate` calls it), the segment one function (`pls::smear_seg`; `View::smear` calls it).
- No silent no-op: `PHXBLUR=1` with no exposure of camera 0 or 1 stops the run at start, naming the files looked for
  (both with and without the row-time model). `run_profile.sh`'s `RP_NEEDS_EXPO=PLS` drops only keys starting with
  `PLS`; `PHXBLUR` on the command line is kept and now runs without the model where exposures exist, or stops where
  they do not. TUM-VI: the dataset's `dso/cam<k>/times.txt` holds the exposure per image (`filename timestamp[s]
  exposuretime[ms]`); written as `t_ns,exposure_s` lines and given as `CAM0_EXPO` / `CAM1_EXPO` it would feed this path
  (provided the tracks file's frame stamps are those times; not checked). Not built.
- The start line `PHXBLUR: smear data from the row-time model ...` or `PHXBLUR: smear data alone (the row-time model
  off): exposures loaded for PHXBLUR, frames with exposure cam0 N cam1 N of M ...`, and at the end `PHXBLUR:
  cross-blurred alignments K (tried T ...)` (counters `photo/track.rs` `XB_TRY`, `XB_OK`; they add up over the starts of
  a run that restarts, VIAT).
- A behaviour change outside the default, by design: with the row-time model set up but not used by the front end
  (`PLSFE=0`, or only `PLSLOG`), PHXBLUR now acts (it did nothing before).
- Rig: `rig.rs` `expand` knows `${VAR:-default}` (the default when VAR is unset or empty); `rigs/aria_rgb.rig`:
  `CAM2_CAL=${RGBCAL:-vrs:rgb}`, `CAM2_RECORDS=${RGBCSV:-vrs:rgb}`.

**Verification on c2** [meas] (`out/one_crate/oc_bit.txt`, lines `[... vs c2]` and prefix `C`):

| check | against | recording | verdict |
|---|---|---|---|
| PHXBLUR off, default profile / `PROFILE=none` (`oc_chk.sh c2 off`) | build/srif_u6 (= srif_u7) | R_01_easy 300; sequence_2_11 600, sequence_3_12 600, room1 300 | identical (trajectory, obs log, log lines) on all five |
| PLS on (default profile) + `PHXBLUR=1` [Cxbpls] | oc_bin/a2 (= lp_bin/m6) | sequence_4_11 3000 | trajectory and obs log identical; +2 log lines, the new ones ("smear data from the row-time model", the count: 1468505 cross-blurred alignments of 1492306 tried) |
| PLS off (`PLS=0`), PHXBLUR=0 [Cnopls0] | build/srif_u7 with `PLS=0` | sequence_4_11 3000 | identical: nothing leaks |
| PLS off, PHXBLUR=0 against PHXBLUR=1 [Cnopls1] | c2 itself | sequence_4_11 3000 | it acts: 1475015 cross-blurred alignments of 1499093 tried; correlation losses (front end's "lost by zncc" at frame 2800) 344319 -> 260242 (-24 %), points lost per frame 176.8 -> 152.9, tracked per frame 334.4 -> 358.2 (with PLS on, PHXBLUR=1: 261627, 153.5, 357.3) |
| the smear's inputs and segment with and without the row-time model (unit test `pls::tests::xb_smear_same_with_and_without_pls`) | | 5 frame states x 2 cameras x 3 pixels, one exposure unknown | the same bits (`assert_eq`), and the same rate as the model's `FrSh` |
| PHXBLUR=1 without exposures (`oc_chkc.sh`: TUM-VI room1, no profile) | | room1 | stops at start, 0 poses: "PHXBLUR: no exposure of camera 0 or 1 (<PHDIR>/cam0/expo.csv, cam1/expo.csv; PHDIR=...): the cross-blurred alignment needs the exposure of every image (...)" (`out/one_crate/oc_noexpo.txt`) |
| aria_rgb rig with the side files given [Crigrgb] | gen_bin/i5 with the phase-A rig file (i5 does not know `${VAR:-default}`: `out/one_crate/aria_rgb_HEAD.rig`) | sequence_2_11 600 | identical |
| aria_rgb rig without side files [Crigvrs] | c2 with `CAM2_CAL=vrs:rgb CAM2_RECORDS=vrs:rgb` | sequence_1_19 600 | identical (log lines too) |
| unit tests (`oc_build.sh t2`) | | | 44 pass (the new test included), 1 ignored |
| `srif/regress.sh full` (`out/one_crate/regress_full_stepB2.out`) | srif/regress/*.ref | | REGRESS PASS (46 checks), stored comparisons exact, `srif/regress/` unchanged; unit tests estimator 44, f32 40 (the new test passes in both); builds double, single, cuda, cuda + single without warnings |

**Frozen:** `build/srif_u8` = `out/jobs/oc_bin/c2` (cmp); `srif_u7` and older kept. `srif/target/vrs/release/srif`
(what run.sh takes by default) is still `srif_u7`'s binary: rebuild it with the default build line of the README when
u8 is to be the default binary; no default of run.sh or the profiles changed.

**Flagged (step B2).** (1) Two new log lines with `PHXBLUR=1`, also with the row-time model on (the source line and
the count): the only difference against a2 / m6 on that path. (2) `PHXBLUR` now acts with the row-time model set up
but not in the front end (`PLSFE=0`, `PLSLOG` alone), where it did nothing before. (3) The counters add up over the
restarts of a run (VIAT). (4) The TUM-VI exposure route is described, not built; whether its stamps match the tracks'
frame times was not checked. (5) No score was run (night scores with PLS off: a later run).
