# Consolidation: start alignment, calibration start, parasitic light and the Earth's rotation in one crate (2026-11-25)

`srif/core_all` (package `srif-all`, library `srif`, binary `srif_all`, feature `vrs`) = `srif/core` (S: start
alignment, C: calibration start, `.vrs` reader) + P (parasitic-light row time, from `srif/core_pls`) + E (the
Earth's rotation, from `srif/core_earth`). Frozen binaries `out/jobs/ca_bin/v1`, `v2` (identical code sections; v2
is the binary of every measurement). Everything that was run, in order: `out/jobs/ca_status.txt`; all tables:
`out/jobs/ca_tables.log` (`ca_tables.sh`), `ca_tables_n.log` (`ca_tables_n.sh`). Configurations:
`out/jobs/ca_mklists.py`, per-recording parts resolved by `out/jobs/ca_wrap.sh`.

## Conclusions

1. **The merge is exact.** With P and E off the binary is `build/srif_u2` (core); with P alone it is
   `pl_bin/srif_pls_v6`; with E alone `er_bin/v1`: trajectory, observation log, log lines and state log, on 300-400
   frames in 17 configurations, on three full-length recordings, on every start of the start test and on 4 turn-test
   clips (section 2). The regression suite pointed at `srif-all` passes (section 2). P and E share no code path; the
   two files both touched (`calx.rs`, `io.rs`) had their changes in different functions.
2. **SCPE is better than SC on most judges, not on all** (two rounding samples of each, section 3): better on the
   turn test (above all on the daylight clips of glasses A), the mean benchmark score of the training recordings, the
   mean ATE, the 5 s window error (training recordings and R_01..R_07), the size of the steady rate and the turn
   term; one marginal set-1 start of the start test more runs away (item 4).
   **Where SCPE is worse than SC, outside the rounding spread**: the scores of sequence_2_12, R_13_15cp,
   sequence_1_20 and R_11_5cp; the ATE of R_05..R_07 and of R_13 / 2_12 / 1_20. These are P's (SCP shows the same, E
   changes them by less than the spread), and they are what the parasitic-light report found with one sample: the
   sunlit negative heading rate that the row time made is gone, the positive rate left no longer cancels on those
   recordings. Two samples confirm it.
3. **E on top of P** (SCPE against SCP) changes nothing beyond the spread by day; at night the heading rate falls
   slightly (rate test, night stratum, and full-length sequence_4_11), the score and the ATE of the two night
   recordings improve, and it keeps the turn-test clip R_12_10cp c5 that SCP loses (item 4).
4. **The failures asked about**: the cold start of **sequence_4_10** holds in SC, SCP and SCPE (start test T16 ok,
   identical numbers; full length runs in both samples of all three). The fragile night clip **sequence_4_11 c3**
   runs in every sample of SCP, SCPE and SCE. New ones:
   - turn test, **R_12_10cp c5 lost by SCP in both samples** (not by SCPE, SC): with P the alignment accepts an early
     frame with a start velocity far above the reference run's (SC refuses the same frame with a slightly higher
     cost and starts later). A threshold effect of the alignment's acceptance test that P happens to trigger; it
     would be the alignment's to fix.
   - start test, **C14 sequence_1_15 true start (set 1 test, corners only) "ran away" with SCPE**: already marginal
     in SC; deterministic (the ROWCHUNKS=0 sample is identical), E alone (SCE) the same, the sign-flipped Earth term
     not lost. In these start tests P was off on all set-1 starts (their `expo.csv` did not exist yet when the tests
     ran).
5. **Recommended default per device family** (`srif/profiles/`, prepared, not switched on):
   - **Aria**: SCPE with the calibration states started from the factory values (no thermal table): `aria.env`.
     Equivalent to SCPE with the table within the rounding spread on the turn test and four training recordings
     (section 4); one configuration for every recording (tables exist only for the training recordings).
     The cost of item 2 is real and should be weighed: P improves every local judge (turn test, 5 s window error,
     turn term) and the score on balance, and loses points on four recordings until the remaining positive steady
     rate is dealt with.
   - **TUM-VI**: S alone (now run.sh's default): `tumvi.env` adds nothing. The Aria profile on TUM-VI leaves exactly
     S (full length room1, corridor1, outdoors4 identical to the stored S runs).

## 1. The merged crate

`out/jobs/ca_mkcrate.sh`: `cp -a core core_all`, then the source diffs of `core_pls` and `core_earth` against `core`
(`out/jobs/ca_pls_src.diff`, `ca_earth_src.diff`) applied with `patch` (both copies were made from core's present
tree; each differs from core only in its own files). `calx.rs`: P in `CalX::z0` and `intr_refresh`, E in
`transition_cal` (applied with an offset of 3 lines, no conflict); `io.rs`: P in the two `Ob` constructors, E in
`load` and new functions after it. The `GINJ*` experiment switches came with E at no cost (one test at load).
After the first regression run: doc comments of `pls.rs` / `rs.rs` de-indented (they were compiled as doctests),
five unit-test tolerances of `pls.rs` / `rs.rs` made precision-aware with `crate::tol` (they failed in single
precision); code sections unchanged (v1 = v2, `ca_textcmp.sh`). README: `core`'s plus the sections of the two copies
and "Row time, Earth's rotation, calibration states and start alignment together" (where P's measurement shift and
E's gyroscope term meet the calibration states and the start alignment), "Verification of the consolidation"
(`out/jobs/ca_mkreadme.py`, from snapshots `ca_readme_src_*.md` of the three READMEs).

**Files of `core_all` that differ from `core`**: `Cargo.toml` (package `srif-all`, binary `srif_all`, header),
`README.md`; `src/calx.rs`, `src/io.rs`, `src/lib.rs`, `src/linearize.rs`, `src/main.rs`, `src/nav.rs`,
`src/optimize.rs`, `src/photo/fe_gpu.rs`, `src/photo/mod.rs`, `src/photo/track.rs`, `src/points.rs`, `src/sim.rs`,
`src/slide.rs`; new: `src/pls.rs`, `src/rs.rs`. (`build.rs`, `examples/` and every other source file identical.)
Workspace: `"core_all"` added to the members of `srif/Cargo.toml`.

## 2. Exactness

| check | against | result |
|---|---|---|
| 300 frames R_01_easy: reference, S, C, SC (state logs); 400 frames sequence_2_11 SC | `build/srif_u2` | identical (`ca_bit_a.log`) |
| 300-400 frames sequence_2_11 / R_12_10cp: P, C+P, S+C+P, S+C with P off | `pl_bin/srif_pls_v6` | identical |
| 300-400 frames sequence_2_11, R_01_easy, sequence_4_10: E vertical, C+E vertical, C+E full + Coriolis, S+C+E, S+C+E full + Coriolis + `EARTHJAC` | `er_bin/v1` | identical |
| full length R_11_5cp S+C / R_11_5cp C+P / sequence_1_19 C+E full + Coriolis | stored `MG2sc` / `PLks` / `ERfc` | trajectories identical; log lines apart from the table path and the `.vrs` source line (SC) and the thread-dependent 'photo frame' lines (stored P, E runs had 1 thread) (`ca_full_id.log`) |
| start test, every start, SC | stored `MG2sc` | every start identical (`ca_cmp_st_sc.txt`) |
| turn test, 4 clips, SC | stored `MG2sc` | identical |
| `srif/regress.sh quick` for `srif-all` (`out/jobs/ca_regress.sh`) | stored references | **REGRESS PASS, 38 checks**, every reference exact (`ca_regress_quick.log`; earlier tries `_try1`, `_try2`) |

`ca_regress.sh` is regress.sh with the package and binary of `srif-all`, its own build directories, the estimator
built with `vrs` and R_01_easy's images from the `.vrs` (the PNG files are gone; the references were made from
them), and the digest filtering the `.vrs` reader's "photo: images from" line. Its first run found the three
problems of section 1 (no computation involved: every run digest had identical positions); the second passed every
run, the GPU comparisons and the selftests and failed two more single-precision unit tests, fixed the same way.

## 3. The combination

Configurations (switches as given; per recording by `ca_wrap.sh`):
- **REF**: the old reference (`VIA=0`): stored runs only (`E2`, `Kref2`, `Kref3`, `Kref4`; turn test `ref`, `refR`,
  `refS`; start test `ref`).
- **SC**: `VIA=10 VIAT=5 VIAFIT=5 CAL=r0t0r1t1i0i1gm CALINT=f CALINP=.5 CALGSC=1e-3 CALNO=3e-4 CALHOLD=2
  CALHOLDBG=5e-4 CALOPEN=60 CALFCPL=.07 CALFCPLRW=2e-4 CALMEANHOLD=1 CALMEAN=out/jobs/tc_mean/<seq>.txt` (no table:
  calibration switches off). Stored merge-study runs `MG2sc` / `MG2scR` (reproduced bit for bit, section 2), start
  test `MG2sc`, turn test `MG2sc` / `MG2scR`.
- **SCP** = SC + `PLS=1 PLSINT=1 PLSSMEARP=1.2 PLSSMEAR=5` where `raw/cam0` and `cam1` have `expo.csv` (`CAscp`,
  `CAscpR`). **SCPE** = SCP + `EARTHLAT=<latitude>` (`srif/profiles/aria_latitude.txt`: the eleven surveyed values,
  else 47.3745) (`CAscpe`, `CAscpeR`). **SCE** = SC + E (`CAsce`, `CAsceR`, night recordings).
- Second rounding samples: `ROWCHUNKS=0` (2 threads), tags `...R`.
- Rate test: the pinned thermal law (`out/jobs/sr_ff.env`) instead of C, as the steady-rate study prescribes: `CArS`
  = S + law, `CArSP` = + P, `CArSPE` = + P + E, `CArSE` = + E (night clips); paired against `CArS`, which is paired
  against the stored `ffi`.

**expo.csv / .vrs on disk** (snapshot 2026-11-25 02:30; another pipeline was adding recordings while this ran):
`.vrs` and both `expo.csv`: R_01..R_07, R_11_5cp, R_12_10cp, R_13_15cp, sequence_1_19, 1_20, 2_11, 2_12, 3_17,
3_18, 3_5, 3_6, 4_10, 4_11; `.vrs` without `expo.csv`: sequence_3_16; `expo.csv` without `.vrs`: sequence_3_3, 3_4,
3_7, 3_8, 3_11, 3_15; set 1 (sequence_1_1..1_20): `.vrs` and `expo.csv` for all twenty since 2026-11-24 22:46
(after the start tests below ran).

### Start test (191 starts, 230 frames)

REF (one sample): 35 of 189 ran away, 1 slow. SC (= `MG2sc`), SCP and SCPE (one sample each): no start ran away in
SC and SCP; SCPE changes one verdict against SC (C14 ok -> RUN, item 4). The cold start of sequence_4_10 (T16) is
ok in all four, with identical numbers in SC, SCP and SCPE.

### Turn test (28 clips; mean |heading-change error|, deg, on the 26 clips run by every sample)

| | samples | all | A day (14) | A night (4) | B (8) | lost clips |
|---|---|---|---|---|---|---|
| REF | 3 | 0.489 [0.487..0.492] | 0.562 | 0.606 | 0.304 | none |

SC, SCP and SCPE (two samples each) lower the error of REF a long way; P (SCP, SCPE against SC) lowers it again,
above all on the daylight clips of glasses A, and halves the per-turn term of glasses A; night and glasses B do not
move beyond the spread. Lost clips: sequence_2_11 c4 in SC, SCP and SCPE; R_12_10cp c5 in SCP. SCE (night clips
only, one sample): none lost.

### Rate test (43 clips; paired differences)

With S and the pinned thermal law as the base (`CArS`, paired against the stored `ffi`: S changes nothing beyond the
spread), P moves the sunlit stratum S as in `parasitic_light.md` 5.2, the shade and R_12_10cp strata less, glasses B
slightly and the night stratum not at all; E alone (SCPE against SCP, SCE against SC) lowers the night stratum
slightly and nothing else. SCP against the stored `PLffs` (P without S): no stratum moves beyond the spread.

### Full length, the 11 training recordings (two samples each but REF)

Score, ATE, 5 s window error, steady rate b and turn term k per recording: `ca_tables.log`. SCPE against SC: mean
score and mean ATE better; b moves to positive on every sunlit recording of glasses A, glasses B moves little, night
(4_11) moves down with E; the turn term falls. SCE (night): both night recordings above SCP.

**R_01..R_07**: error per 5 s window lower with P (SCP, SCPE against SC; outside the rounding range of this mean),
above all on R_06 and R_07; ATE worse with P on R_05, R_06 and R_07 (both samples).

**TUM-VI guard**: the Aria profile on room1, corridor1, outdoors4 (full length) is identical to the stored S runs
(`MG2sc` there = `STg`): no thermal table, no `expo.csv`, no latitude (`ca_prof.log`).

**Is SCPE at least as good as SC on every judge?** No. Better beyond the spread: turn test, rate test (sunlit and
night strata), mean score, mean ATE, 5 s window error (training and R_01..R_07), steady rate and turn term, the
scores of sequence_2_11, 3_17, 3_18, 4_11. Worse beyond the spread: the scores of sequence_2_12, R_13, 1_20, R_11;
the ATE of R_05..R_07, R_13, 2_12, 1_20; the start test by one marginal start (C14). Inside the spread: R_12, 1_19,
4_10 scores; the night turn-test clips; glasses B everywhere.

## 4. The calibration states without a thermal table (for set 1 / set 3)

Request: the test recordings have no thermal table; the profile must not lose the calibration states for that.
Which switches need the mean (`calx.rs`, `setup_start`; core README "Calibration start"): `CALMEAN` (the table),
`CALMEANHOLD` (takes the mean at the release; needs `CALMEAN` and `CALHOLD`), `CALPIN` (pins to the mean). Every
other switch of the start (`CALHOLD`, `CALHOLDBG`, `CALOPEN`, `CALFCPL`, `CALFCPLRW`) and the priors (`CALINP`,
`CALGSC`, `CALNO`) work around the factory values. **No-table form** (SCPEn, tag `CAscpen`): S + `CAL=r0t0r1t1i0i1gm
CALINT=f CALINP=.5 CALGSC=1e-3 CALNO=3e-4 CALHOLD=2 CALHOLDBG=5e-4 CALOPEN=60 CALFCPL=.07 CALFCPLRW=2e-4` + P + E.

| | SCPEn (1) |
|---|---|
| turn test, 27 clips (those SC runs) | 0.189 (A day 0.163, night 0.483, B 0.092) |
| score R_12_10cp / 2_11 / 1_19 / 4_11 | 74.1 / 60.5 / 93.3 / 56.3 |
| mean of the four: score, ATE (m), 5 s error (%) | 71.0, 0.99, 1.285 |
| steady rate b (deg/min) of the four | +0.044 / +0.142 / +0.007 / +0.185 |

**Equivalent to SCPE with the table within the rounding spread** (two samples of SCPE with the table on the same
judges; the score of sequence_4_11 is the one value at the edge, its rate and ATE are inside), as the calibration
study found. Decision: **the
Aria profile uses no table at all** (`CALMEAN`, `CALMEANHOLD` removed): the same configuration on every recording,
no file the test recordings lack; `RP_CALMEANDIR=<dir>` plus `CALMEANHOLD=1` in a profile would still use a table
where one exists (implemented in `run_profile.sh`). The calibration states stay off on recordings that are not
LaMAria (`RP_LAMARIA_ONLY=CAL`: on TUM-VI plain states cost 0.3-0.8 m, calibration_thermal.md 5.4).

**Set 1 / set 3 through `out/jobs/s1b_run.sh`** (it adds S itself; the switches are the same for every Zurich
recording: all twenty set-1 recordings have both `expo.csv` now, and the latitude 47.3745 of the table's '*' line
is within 0.006 deg of every set-1 GPS mean of `s1b_meta.txt`, 2e-4 of the term):

    bash out/jobs/s1b_run.sh <tag> BIN=<R>/out/jobs/ca_bin/v2 CAL=r0t0r1t1i0i1gm CALINT=f CALINP=.5 CALGSC=1e-3 \
      CALNO=3e-4 CALHOLD=2 CALHOLDBG=5e-4 CALOPEN=60 CALFCPL=.07 CALFCPLRW=2e-4 PLS=1 PLSINT=1 PLSSMEARP=1.2 \
      PLSSMEAR=5 EARTHLAT=47.3745

(`<R>` = the estimator directory, absolute; one line in practice.) A recording without `expo.csv` would make
`PLS=1` refuse to start; for set 3 check that each recording has both files (or run through `run_profile.sh aria`,
which drops `PLS*` then). Checked end to end on **sequence_1_18** (`ca_s1check.log`): the run with exactly these
switches and run.sh's S default completes (3350 poses, 38.8 ms/frame at 2 threads); its log shows the calibration
start ("hold 2 s, open 60 s, focal lengths coupled"), the estimated intrinsics (f +0.48 / +0.39 px) and gyroscope
matrix, `PLS: ... frames with exposure cam0 3360 cam1 3360 of 3360`, mean shift 0.055 px, and `EARTH: latitude
Some(47.3745)`; `run_profile.sh aria` on the same recording gives the identical trajectory and log.

## 5. Profiles (prepared; no default switched)

- `srif/profiles/aria.env`: what is added to run.sh's defaults (S since 2026-11-24) for Aria: the no-table
  calibration start, P (`RP_NEEDS_EXPO=PLS`), E (`RP_LATTAB=aria_latitude.txt`), `RP_LAMARIA_ONLY=CAL`.
- `srif/profiles/tumvi.env`: nothing (S is run.sh's default).
- `srif/profiles/aria_latitude.txt`: the eleven surveyed latitudes (earth_rotation.md section 2), `*` 47.3745 (their
  mean; every LaMAria recording is from the same site).
- `srif/run_profile.sh <profile> <tag> <seq> [ENV=val ...]`: run.sh with the profile's keys, the `RP_*` keys resolved
  per recording, `BIN` default `out/jobs/ca_bin/v2`.
  Verified (`ca_prof.log`, `ca_prof2.log`, `ca_prof3.log`): profile = the measured `ca_wrap.sh` configuration
  (SCPE with table on 400 frames of R_12_10cp, sequence_1_19, R_03_easy for the first version; SCPEn on 400 frames
  of R_12_10cp and full length sequence_1_18 for the final one): identical trajectories; on TUM-VI the Aria profile
  = S (three recordings full length, room1 again with the final version); tumvi profile = S.

## What I could not determine

- Why the alignment accepts a wrong velocity on R_12_10cp c5 with P where it refuses without:
  a cost difference at the acceptance threshold, not traced further. SCPE keeps the clip; one clip.
- Whether the C14 start (sequence_1_15) is lost with P on too (P was off on all set-1 starts when the tests ran);
  the start test has not been repeated since the set-1 `expo.csv` files appeared.
- The cause of the remaining positive steady rate with P that costs the four recordings of
  item 2: not this work's subject (steady_rate.md, earth_rotation.md: not the gyroscope side).
- SCPEn has one sample and four full-length recordings; its equivalence to SCPE is a rounding-level statement on
  those, not a measurement of the whole set.
- The REF 5 s window errors of R_13, 3_17, 3_18 (stored `E2` runs: 150 %, the evaluation against `pgt_imu` does not
  work for them) were not looked into.
- `PLSINT=2`, `PHRELIN=1`, the GPU paths and lifted points with P: not run (P refuses GPU and lifted points).
