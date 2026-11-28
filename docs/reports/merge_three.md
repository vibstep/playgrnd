# Merge of core_pre, core_start, core_hist into srif/core (2026-11-25/26)

## Conclusions

1. **Merged.** `srif/core` (package `srif`, binary `srif`) now holds all three features behind their switches, all
   off by default: the RC pre-integrator and the further IMU calibration fields (`PREINT`, `PRESEG`, `PRETD`,
   `IMURAW=phdir`, `CAL` tokens `gs g2 ao gn an`; from `core_pre`), start rule 2 and its safety net (`VIARULE=2`,
   `VIAVMAX`, `VIASN*`; from `core_start`, the final code = `out/jobs/sx_bin/v1`, the only version after v0), and
   historical keyrigs with re-acquisition (`HIST*`, mode `spin`; from `core_hist`, source of `hk_bin/v8`). Frozen
   binary: `out/jobs/mg_bin/srif_merged` (features `vrs`).
2. **Nothing changed with the switches off** [measured]: the merged binary equals `build/srif_u5` bit for bit
   (trajectory without the wall time, observation log, log lines) on 300 frames of R_01_easy (Aria profile and
   `PROFILE=none`), sequence_2_11 (Aria profile) and TUM-VI room1. `srif/regress.sh quick`: REGRESS PASS, 38 checks,
   every stored reference exact; `regress.sh full`: REGRESS PASS, 46 checks, every stored reference exact.
3. **Each feature alone equals its agent's frozen binary bit for bit** [measured]: PREINT (plain; with
   `PRESEG=zoh IMURAW=phdir PRETD=-0.499`; with `gs` open; 900 frames of sequence_2_11 with row time, Earth's rate and
   the calibration hold/opening) against `pr_bin_srif_pre_v4`; VIARULE=2 (600 frames of sequence_3_12, R_01_easy with
   both profiles) and VIASN=10 with rule 1 (sequence_3_12, which restarts at frame 45) against `sx_bin/v1`; HIST
   (spin clip sequence_3_17 c1 with `HISTGATE=20` and with `HISTGAPMIN=30`: trajectory, log, state log, keyrig log;
   300 frames of R_01_easy) against `hk_bin/v8`.
4. **No code conflict.** The three patches touch disjoint places; `lib.rs` and `main.rs` were touched by two patches
   each, at different lines, and `patch` applied them without fuzz. Only `README.md` needed hand work (the start
   section's hunk was rejected because the pre section had moved the file's end).
5. **Edits of my own** (all outside the computation with the switches off; `out/jobs/mg_check.txt` lists every file
   against the copy that changed it): (a) `calx.rs`: `ao` together with `gm` or `am` is refused with a message (the
   known defect); (b) `main.rs`: the mode `spin` refuses `SIMGS .. SIMAN` (they are made by `sim::make` only and would
   be ignored silently); (c) `pre/factor.rs`: the tolerances of three unit tests through `crate::tol` — they failed in
   single precision (numerical derivatives of an f32 prediction against double tolerances; `core_pre` never ran its
   tests in f32); in double `tol(x) = x`, unchanged; (d) `Cargo.toml`: the feature `rc_tests` and the head comment;
   (e) README sections, `pre/CHANGES.md` (one line on the move).
6. **Interactions**: all three together run without panic or non-finite numbers on 2000 frames of sequence_3_12 and
   sequence_2_11 and on three spin clips, also with the fitted row-time values, `VIASN` and a further field; a restart
   drops the keyrigs (tested with 19 keyrigs alive at the restart). Coordinator's c2: on sequence_1_15 with the fitted
   row-time values rule 1 diverges as reported (6.26 deg tilt candidate, 68 m/s), rule 2 takes the earlier candidate
   of frame 40 (2.58 deg, 0.52 m/s) and stays below 1.99 m/s.
7. **Not verified**: see the last section (the `rc_tests` of the vendored RC files, never compiled anywhere;
   the f32 versions of the numerical-derivative tests are weak, as in the rest of the crate; HIST on the GPU stays
   refused).

## What conflicted and how it was resolved

| file | touched by | resolution |
|---|---|---|
| `src/lib.rs` | pre (`pub mod pre;`), hist (`pub mod hist; pub mod histsim;`) | both hunks, different lines; no conflict |
| `src/main.rs` | start (`run_from`: `VIASN*` before the loop and after the alignment's own restart), hist (mode `spin`, `hist_setup`, `SpinLog`, `hist_report`) | both, different lines (offsets 22 lines); plus the `spin` refusal of `SIMGS..SIMAN` |
| `README.md` | all three | by hand (`out/jobs/mg_readme.py`): the `core_pre` banner removed, one paragraph on the three features after the consolidation paragraph, the sections "RC pre-integrator", "Start rule 2", "Historical keyrigs" at the end in that order with their opening paragraphs and build lines rewritten for package `srif`, a hooks table added for pre (it had none), the hooks tables of start and hist updated, a new section "Merge of the three experiment features" with the interactions table |
| `Cargo.toml` | pre (`rc_tests = []`), all (package and binary names, head comment) | union of features: `rc_tests` (from core_pre); core_start and core_hist added no feature; no copy added a dependency |
| every other file | one copy only | taken as it is in that copy (`mg_check.txt`: equal to the copy's file, except `calx.rs` (+ the refusal) and `pre/factor.rs` (+ the test tolerances), `pre/CHANGES.md` (+ one line)) |

Patches: `out/jobs/mg_patch_{pre,start,hist}.diff` (`diff -ruN` against the pristine core, Cargo.toml and target dirs
excluded); pristine copy `out/jobs/mg_core_orig/` (= `srif/core` before the merge, = the source of `srif_u5`). The
copies' sources predate their frozen binaries (core_pre last change 20:43, `pr_bin_srif_pre_v4` 20:44; core_start
15:04, `sx_bin/v1` 15:05; core_hist 19:19, `hk_bin/v8` 19:20), and the bit checks confirm the binaries are of them.

## Verification

Scripts: `out/jobs/mg_va.sh` (a, b), `mg_vd.sh` / `mg_vd2.sh` (d runs), `mg_vc.sh` (c), `mg_c2.sh`, `mg_vsn*.sh`
(restarts), `mg_refuse.sh`, `mg_regress.sh`; comparator `mg_bit.sh` (copy of `sw_bit.sh`) and `mg_clip.sh`
(clip comparator); verdicts `out/jobs/mg_bit.txt` (in its first 14 lines the binary labels are empty by a script bug
that was fixed afterwards; the binaries are listed in line 18). Builds: `out/jobs/mg_build.sh` into `srif/target/mg`,
`mg32`, `mgcu`, `mgcu32` (all through `memguard.sh`); binaries frozen in `out/jobs/mg_bin/` (`m1` = the first merged
build, `srif_merged` = the final build: its `.text` section is byte-identical to `m1`'s, the only later source change
being test code; `m32`, `mcu`, `mcu32`).

### a. All switches off against build/srif_u5

| run | trajectory | observation log | log lines |
|---|---|---|---|
| R_01_easy 300 frames, Aria profile | same | same | 0 of 26 differ |
| R_01_easy 300 frames, `PROFILE=none` | same | same | 0 of 14 |
| sequence_2_11 300 frames, Aria profile | same | same | 0 of 26 |
| TUM-VI room1 300 frames (no profile) | same | same | 0 of 13 |
| R_01_easy 300, final binary `srif_merged` | same | same | 0 of 26 |

### b. Each feature alone against its agent's frozen binary

| run | against | trajectory | obs. log | log lines | other |
|---|---|---|---|---|---|
| R_01 300, `PREINT=1` | pr_bin_srif_pre_v4 | same | same | 0 of 27 | |
| R_01 300, `PREINT=1 PRESEG=zoh IMURAW=phdir PRETD=-0.499` | pr v4 | same | same | 0 of 28 | |
| R_01 300, `PREINT=1 CAL=r0t0r1t1i0i1gmgs` | pr v4 | same | same | 0 of 28 | gs state printed |
| sequence_2_11 900, `PREINT=1` (row time, Earth, hold 2 s + opening 60 s) | pr v4 | same | same | 0 of 30 | |
| sequence_3_12 600, `VIARULE=2` | sx_bin/v1 | same | same | 0 of 59 | takes the frame-40 candidate from the pool |
| R_01 300, `VIARULE=2`, Aria profile / `PROFILE=none` | sx v1 | same / same | same / same | 0 / 0 | |
| sequence_3_12 600, `VIASN=10` (rule 1) | sx v1 | same | same | 0 of 77 | restart at frame 45 |
| clip sequence_3_17 c1, `HIST=1 HISTGATE=20` | hk_bin/v8 | same | (not written) | 0 of 29 | state log same, keyrig log same; 50 keyrigs, 2080 found again |
| same + `HISTGAPMIN=30` | hk v8 | same | | 0 of 29 | state, keyrig logs same; 49 keyrigs, 1385 |
| R_01 300, `HIST=1 HISTGATE=20` | hk v8 | same | same | 0 of 29 | |
| R_01 300, all three + `gs`, final binary | m1 | same | same | 0 of 31 | |

### c. All three together (and each alone), merged binary

2000 frames through `srif/run.sh` (Aria profile, OBSLOG off). Columns: largest |v|, |ba|, |bg| over the run, path,
ATE / 5 s window error against `pgt_imu` (sequence_2_11 only; `run.sh`'s evaluation), keyrigs adopted / points found again, time per frame (2 threads, loaded machine). `H` = `HIST=1
HISTGATE=20`; `fit` = `PLST0=0.35 PLST01=0.35 PLSEPS=89 PLSEPS1=89 PLSSMEARP=0.8`; `x` = fit + `VIASN=10
CAL=r0t0r1t1i0i1gmgs`. Non-finite numbers: none in any trajectory; panics: none in any log.

**sequence_3_12** (no pseudo ground truth; the start that diverged with rule 1):

| cfg | max v m/s | max ba | max bg | path m | keyrigs / found | ms/frame |
|---|---|---|---|---|---|---|
| off (rule 1) | 262 | 0.483 | 0.0075 | 26188 | - | 59.5 |
| PREINT=1 | 256 | 0.392 | 0.0079 | 25823 | - | 62.6 |
| VIARULE=2 | 2.16 | 0.296 | 0.0032 | 250.6 | - | 64.2 |
| H | 261 | 0.483 | 0.0071 | 26055 | 24 / - | 60.2 |
| PREINT + VIARULE=2 + H | 2.17 | 0.293 | 0.0033 | 250.6 | 183 / 8965 | 79.3 |
| all + fit | 2.16 | 0.295 | 0.0032 | 250.8 | 187 / 9371 | 78.0 |
| all + x | 2.16 | 0.295 | 0.0032 | 250.8 | 188 / 9932 | 81.0 |

**sequence_2_11** (training, pgt):

| cfg | max v | max ba | max bg | ATE se3 m | rpe 5 s | keyrigs / found | ms/frame |
|---|---|---|---|---|---|---|---|
| off | 1.85 | 0.093 | 0.0034 | 0.131 | 0.046 m (1.00 %) | - | 58.1 |
| PREINT=1 | 1.84 | 0.096 | 0.0034 | 0.131 | 0.046 m (0.99 %) | - | 62.1 |
| VIARULE=2 | 1.85 | 0.093 | 0.0034 | 0.131 | 0.046 m (1.00 %) | - | 54.9 |
| H | 1.84 | 0.093 | 0.0034 | 0.126 | 0.046 m (1.00 %) | 164 / 6014 | 55.5 |
| all three | 1.85 | 0.096 | 0.0034 | 0.127 | 0.047 m (1.01 %) | 168 / 7164 | 59.5 |
| all + fit | 1.86 | 0.083 | 0.0033 | 0.129 | 0.047 m (1.03 %) | 145 / 6372 | 59.4 |
| all + x | 1.85 | 0.083 | 0.0033 | 0.128 | 0.046 m (1.00 %) | 157 / 5849 | 60.7 |

(VIARULE=2 is identical to rule 1 on sequence_2_11's start: same candidate.)

### c2 (coordinator). sequence_1_15, fitted row-time values, first 2000 frames (`out/jobs/mg_c2.txt`)

| rule | candidate taken at the end of the grace time (frame 45) | largest |v| first 100 s | over the run |
|---|---|---|---|---|
| 1 | the last one: \|v0\| 0.859 m/s, tilt change 6.26 deg, fit 4.85 sigma (= `S1p.log`) | 20.4 m/s (at 99 s) | 68.4 m/s |
| 2 | "earlier candidate": the attempt at frame 40, \|v0\| 0.523 m/s, tilt change 2.58 deg, scale test 1.05, re-fitted on frames up to 45: fit 3.27 sigma, parallax 0.044 rad; prior sd 0.26 / 0.1 m/s | 1.99 m/s (at 32 s) | 1.99 m/s |

### d. Unit tests, single precision, GPU builds

| item | result |
|---|---|
| `cargo test --release -p srif --features vrs` | 36 passed, 1 ignored (`obs4::model4_time`, ignored in core too): the 29 of core + `hist::tests::{keyrig_jacobians, anchor_rows}` + 5 `pre::factor::tests` (the vendored RC tests are behind `rc_tests`, not compiled, as in core_pre) |
| same with `--features f32,vrs` | first run: 3 `pre::factor` tests FAILED (tolerances for double); after the `crate::tol` change 32 passed, 3 ignored |
| f32 binary `m32`, 300 frames R_01 | runs; against double within 1.96 mm (off), 1.43 (PREINT), 1.96 (VIARULE=2), 1.96 (HIST), 1.53 mm (all three) |
| `cuda,vrs` and `cuda,f32,vrs` builds | compile without warnings (CUDA 13.5, RTX 2080 Ti) |
| cuda binary with `GPU=0` | = CPU binary bit for bit (off, and all three on) |
| cuda binary `GPU=1`, `PROFILE=none` (the GPU refuses PLS, which the Aria profile turns on) | positions within 0.38 mm of the CPU (off), 0.34 mm (PREINT + VIARULE=2); f32 + cuda 1.03 mm / 1.03 mm (regress tolerance 2e-2) |
| cuda `GPU=1 HIST=1` | refused: "HIST is not supported on the GPU paths" (as in core_hist) |
| (void) `d_cu1*` lines of `mg_bit.txt` | the GPU runs with the Aria profile: refused by PLS, and A was the CPU binary; redone as `d2_*` |

### e. Regression suite

`srif/regress.sh quick` (with `RUST_TEST_THREADS=4 RAYON_NUM_THREADS=4`; `out/jobs/mg_regress_quick.log`): **REGRESS
PASS (38 checks, mode quick)**, every stored reference exact, GPU comparisons included.

`srif/regress.sh full` (`out/jobs/mg_regress_full.log`): **REGRESS PASS (46 checks, mode full)**: every stored
reference exact (R_01 configurations, the second calibration set `calfg`, TUM-VI room1, simulations, single
precision), the live comparisons within their tolerances (GPU all stages 0.43 mm, GPU single 0.49 mm, tracker GPU =
CPU). No reference was re-recorded.

## Interactions

| combination | verdict | how tested |
|---|---|---|
| `HIST=1` with `PREINT=1` | works together | the keyrig columns go behind ALL calibration columns (`hist_setup` after `cal::setup`; the further fields' columns are counted in `n_cal` like every calibration block), the keyrig's velocity/biases are eliminated through the inertial rows of whichever integrator built them; runs of section c (2000 frames of two recordings, three clips; with `CAL=...gmgs` in "all + x"): no panic, no NaN, errors as with HIST alone |
| `HIST=1` with the further IMU fields | works together | "all + x" (gs open) on both recordings; the `hist_cut` path (`HISTANCH=0`, for the record only) skips the camera columns up to `n_cal_p`, the IMU columns are not touched by it |
| `HIST=1` with `VIARULE=2` and `VIASN` | works together; a restart drops the keyrigs | a restart of either kind returns from `run_from`, which builds a new `Brk`; keyrigs (`w.hist`), kept points (`pt`) and the front end's templates (`ph`, a field of `Brk`) go with it (no static state in `hist.rs`, `points.rs`, `slide.rs`, `photo/`). Runs (`mg_vsn.txt`, `mg_vsn3.txt`): sequence_1_15, `VIASN=60 VIASNV=1.9` + PREINT + HIST: 19 keyrigs adopted, restart at 32.2 s, final report "adopted 41" = the adoptions after the restart only, 523 poses, max 1.76 m/s; sequence_3_12 rule 1: 2 keyrigs, second restart at frame 91, final count = last segment's 81. `HISTLOG` is re-created at the restart (holds the last start only) |
| `PREINT=1` with the row-time model, Earth's rotation, calibration start | as claimed by core_pre | bit-identical to `pr_bin_srif_pre_v4` on 900 frames of sequence_2_11 with the Aria profile (PLS + PLSINT, EARTHLAT, CALHOLD 2 s, CALOPEN 60 s); with the fitted row-time values: runs (section c) |
| `ao` with `gm` or `am` | refused with a message | `mg_refuse.txt`: "CAL: the accelerometer axes offsets (ao) cannot be opened together with gm or am yet ..."; `ao` alone with PREINT runs; a field without PREINT is refused as before. I also refused `am` because core_pre's README says "gm / am" (the am columns also come from the midpoint recursion); only gm's columns were measured off |
| mode `spin` with `SIMGS..SIMAN` | refused with a message | new (these are made by `sim::make` only) |

## Files changed in srif/core

`Cargo.toml`, `README.md`, `src/brk.rs`, `src/calx.rs`, `src/latents.rs`, `src/lib.rs`, `src/linearize.rs`,
`src/main.rs`, `src/nav.rs`, `src/optimize.rs`, `src/photo/mod.rs`, `src/photo/track.rs`, `src/pls.rs`,
`src/points.rs`, `src/sim.rs`, `src/slide.rs`, `src/start.rs`; new: `src/hist.rs`, `src/histsim.rs`, `src/pre/`
(CHANGES.md, defs.rs, factor.rs, mod.rs, imu_types/{mod, imu_calibration_jacobian_indices, imu_calibration_options,
imu_measurement, imu_measurement_model_parameters, imu_noise_model_parameters, signal_statistics}.rs,
lie/{mod, so3}.rs, preintegration/{mod, compensate_jac, imu_utils, motion_integral, pre_integration}.rs).
Nothing else in `srif/` was changed (run.sh, run_profile.sh, profiles, build.sh, regress.sh, the copies and the
workspace members untouched). Outside `srif/core`: only `out/jobs/mg_*` and this report.

## What remains / not verified

- The vendored RC unit tests (`rc_tests`, need `rand`, `rand_distr`) have never been compiled, here or in
  core_pre.
- In single precision the numerical-derivative tests of `pre::factor` (like those of `nav.rs`) are weak checks:
  `crate::tol` scales 1e-5 to about 5e3. The real check of PREINT in f32 is the 300-frame run (1.4 mm from double).
- GPU: `HIST` refused (unchanged); `PREINT` on the GPU paths compared with the CPU only on 300 frames of R_01 with
  `PROFILE=none` (PLS is refused on the GPU anyway).
- The known defect stays: the `gm` / `am` (and possibly `td` / `ta`, never measured) columns from the midpoint
  recursion when `ao` is open; the binary refuses ao with gm/am but not with td/ta.
- I did not delete the copies or change the workspace members (`srif/Cargo.toml` still lists core_pre, core_start,
  core_hist; all four packages have the library name `srif`, which works as long as they are built one at a time,
  as `-p` does).
- Old `out/jobs/mg_*` files of 2026-11-23 belong to an earlier merge (core_m); kept.
