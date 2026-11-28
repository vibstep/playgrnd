# The RC pre-integrator as an alternative inertial factor of the filter (2026-11-25)

Crate `srif/core_pre` (package `srif-pre`, binary `srif_pre`; frozen binary of the results
`out/jobs/pr_bin_srif_pre_v1`): a copy of `srif/core` of 2026-11-25 with the IMU pre-integration of RC
(a library by the same author, MIT; a Rust port of VI-BA's `lib/motion/preintegration`)
vendored into `src/pre/` and made the frame-to-frame inertial factor by the switch `PREINT=1`. Design, switches and
tests: `srif/core_pre/README.md`, section "RC pre-integrator"; changes against RC:
`srif/core_pre/src/pre/CHANGES.md`. Scripts and logs `out/jobs/pr_*`, runs `out/srif/*_PR*` (turn test
`*_YWST2PR*`, rate test `*_SRPR*`), status `out/jobs/pr_status.txt`. The time offsets the conventions refer to:
`report/exposure.md` section 15.

Marks: **[measured]** (a number computed here; script or log named), **[reading]** (my interpretation).

## 1. Conclusions

1. **The port is usable** after one bug fix [measured]: `ImuMeasurementModelParameters::reset` set the scales to 0
   (VI-BA sets them to 1), which makes every default-constructed model divide by zero; and the interval ends were
   made nanoseconds (the port takes microseconds). Everything else is used as it is (`src/pre/CHANGES.md`). Its
   prediction, transition and covariance agree with the filter's midpoint integrator to 5e-8 m, 2e-8 m/s and 1-2 %
   on 0.1 s of a fast synthetic motion; its transition is the derivative of its prediction to 2e-10 (with the
   Earth's terms 5e-10) [measured, unit tests of `src/pre/factor.rs`].
2. **`PREINT=0` is `srif/core`** [measured]: on 300 frames of R_01_easy, default profile and `PROFILE=none`, the
   frozen binary's trajectory, observation log and log lines equal `build/srif_u5`'s (`sw_bit.sh`); the turn test of
   `PREINT=0` equals the stored default (`ST2an6`) clip by clip (0.184 deg).
3. **The integrator does not change the accuracy: parity is all there is** [measured, two rounding samples each]:
   turn test 0.184 / 0.190 (today, P0 / P0R), 0.186 / 0.186 (`PREINT=1` on the converter's segments, P1 / P1R),
   0.186 / 0.190 deg (`PREINT=1` on the raw samples with its own zero-order hold, shifted half a sample: Z / ZR);
   paired differences -0.003..+0.002 +- 0.004 deg against a rounding difference of +0.007. Rate test, paired against
   P0, sunlit stratum S: P0R +0.012 +- 0.016, P1 +0.007 +- 0.013, P1R -0.013 +- 0.016, Z +0.015 +- 0.023, ZR +0.011 +-
   0.016 deg/min. 5 s windows R_01..R_07: 0.490 / 0.486 / 0.489 %. Benchmark score (R_12_10cp, 1_19, 2_11, 4_11):
   P0 71.0 / 71.6, P1 71.6 / 71.3, Z 72.9 / 73.2, and the control T0 (today's integrator on segments cut from the
   raw samples, no hold) 73.6: the scores' spread between nearly identical configurations is about +-2 (sequence_2_11
   alone 60.5-70.6), so Z's +1.7 is not the hold. TUM-VI ATE room1 / corridor1 / outdoors4: 0.030 / 0.205 / 0.911 (P0),
   0.030 / 0.194 / 0.817 m (Z), one sample.
4. **The sample-time convention does change it, by the same amount for both integrators** [measured]: reading the
   samples half a sample early (the zero-order hold on the factory offsets without the shift, `Z0`; or our
   integrator with the samples moved 0.5 ms earlier, `Tp`) costs +0.013 / +0.013 deg on the turn test (0.197 /
   0.197 against 0.184-0.186; paired +0.013 +- 0.009, +0.013 +- 0.009) and once a run-away clip on the rate test
   (`Tp`, sequence_3_18 s1). This is the half sample of `report/exposure.md` 15, seen in the estimator: the hold
   needs `PRETD = -0.499 ms` with the factory offsets.
5. **Nothing here moves the residual positive heading rate** [measured]: rate test S +0.193 (today), +0.200
   (`PREINT=1`), +0.208 (`Z`), +0.219 deg/min (`Tp`), all paired differences within one or two standard errors of 0;
   N and B likewise. The open problem is not the integrator, nor its hold convention.
6. **Cost**: 34.2 -> 37.5 ms per frame on the turn-test clips (+10 %; `PRESEG=zoh` 37.8; full length 2 threads
   41-48 -> 45-50 ms): the port allocates its dynamic 9 x n Jacobians in every step. Not optimized.
7. **Is the half-period shift the only thing to take into account?** For the accuracy, yes [measured, section 6]:
   with it the hold agrees with our integration to 1-2e-6 rad and 1-2e-5 m/s rms per 0.1 s interval (2-7 % of the
   noise of one interval); without it 3.3e-4 rad rms (6 times the noise), +0.013 deg on the turn test and a `td`
   state that moves by exactly -0.498 ms. Stamp jitter, interval ends, the accelerometer's interpolation, bias
   relinearisation (the port integrates again at every call), noise (1-2 %), Earth's rotation: checked, none matters
   (section 6). What remains is engineering: the calibration sensitivity G stays the midpoint recursion's, the GPU
   build (two `srif` libraries), the time per frame and the regression references (section 6, items 4 and 8).
8. **Ready to be the default?** [reading] It can be: it is correct, tested, bit-neutral when off, and at parity.
   It brings no accuracy, costs 10 % time, and the GPU build needs the factor moved into `srif/core`. My
   recommendation: keep `PREINT=0` as the default; if the user wants the VI-BA formulation as the default anyway,
   the changes are (in `srif/run.sh` or `srif/profiles/aria.env`): `BIN=<srif_pre binary>` (or the factor ported into
   `srif/core`), `PREINT=1 PRESEG=zoh IMURAW=phdir PRETD=-0.499` for LaMAria (imu-right, 1 kHz) and
   `PREINT=1 PRESEG=zoh IMURAW=phdir PRETD=-2.5` for TUM-VI (200 Hz); `PREINT=1` alone (on the converter's segments)
   is the same at parity without the raw file and without the shift; re-record the references of `srif/regress.sh`.
   For VI-BA itself the relevant finding is the convention (item 4): its hold on the factory offsets reads the
   inertial series half a sample early (`exposure.md` 15.1, table "For the VI-BA session").

## 2. What was built

- `srif/core_pre`: a copy of `srif/core` (package `srif-pre`, lib `srif`, binary `srif_pre`, features kept), added
  to the workspace. Vendored in `src/pre/` (`out/jobs/pr_vendor.py`): `defs.rs`, `lie/so3.rs`, six files of
  `imu_types/`, four of `preintegration/` (RC; the clone `~/vio_ref/RC` is read-only
  and untouched). Dependencies: only nalgebra (the workspace's 0.35 instead of 0.34: no source change); the
  RC tests need `rand` 0.8 / `rand_distr`, not available offline: gated off.
- `src/pre/factor.rs` (ours): `predict`, `transition` with the signatures of `nav::predict`, `nav::transition`;
  dispatch at the top of those two functions and at the end of `calx::transition_cal` when `PREINT=1`. The
  segments of an inertial factor are handed to `compute_pre_integration` as samples stamped at their end, so the
  zero-order hold of the port integrates each segment's value over exactly that segment; the deltas, their bias
  Jacobians and covariance are mapped to the filter's error coordinates (right-perturbed attitude; RC's
  rotation errors are left perturbations). Earth's rotation through the gyro bias at the first attitude, Coriolis
  with the first velocity.
- `calx.rs` (core_pre only): `PRETD` (ms; a fixed addition to the slicing's td), `PRESEG=zoh` (segments carry the
  raw sample that ends them: RC's / VI-BA's hold on the raw samples), `IMURAW=phdir`.
- Not switched (README): the calibration sensitivity G of `transition_cal` (midpoint recursion kept), the lifted
  points' links (`LIFT`), the row-time model's own motion table (`rs.rs`, which integrates the samples itself and
  keeps working). f32: the port is f64, converted at the boundary; not built with `--features f32`.
- Files changed against `srif/core`: `Cargo.toml` (name, binary), `README.md` (head note, last section),
  `src/lib.rs` (`pub mod pre`), `src/nav.rs` (two dispatch lines), `src/calx.rs` (dispatch in `transition_cal`,
  `pre_td`, `pre_zoh`, `zoh_values`, `IMURAW=phdir`), new `src/pre/` (vendored + `factor.rs`, `CHANGES.md`);
  workspace `srif/Cargo.toml` (member `core_pre`).

## 3. Verification

**Bit identity** [measured, `out/jobs/sw_bit.sh`]: `PREINT=0` against `build/srif_u5`, 300 frames of R_01_easy:
identical (default profile: trajectory, observation log of 6 739 973 bytes, 26 log lines; `PROFILE=none`: likewise,
14 log lines), before and after the `calx.rs` switches (tags prA/prN, prA2/prN2).

**Unit tests** [measured; `JOBS=4 TARGET=pre srif/build.sh test --release -p srif-pre --features srif-pre/vrs --lib
pre::`, log `out/jobs/pr_test.log`]; synthetic motion: rate (0.8 sin 3t, 0.5 + 0.4 t, -0.6 cos 2t) rad/s,
specific force (1.5 cos 5t, 0.3 + 2t, 9.7 + 0.5 sin 4t) m/s^2, 100 segments of 1 ms:

| test | result |
|---|---|
| prediction against the midpoint rule (`nav::predict`) | dp 4.8e-8 m, dv 1.9e-8 m/s, dtheta 7e-17 rad: the closed-form step and the midpoint rule differ at third order in the segment (both compose the same rotation steps) |
| transition against central differences of the prediction (h 1e-6), without / with the Earth's terms | max abs difference 1.8e-10 / 4.9e-10 (attitude, velocity, position and both bias blocks) |
| covariance against the midpoint rule's (sa 7.8e-4, sg 1.7e-4) | traces p 0.991, theta 0.996, v 0.979, ba 1.000, bg 1.000 (one variance per sample of length dt against per-segment variances; no bias-walk cross terms) |
| half a sample, 0.1 s of rate (1.5 sin 4t, 2 + 3t, -cos 6t) and force (3 cos 5t, 1 + 8t, 9.8 + 2 sin 7t) sampled at 1 kHz | rotation / velocity error against the truth: midpoint segments 3.9e-7 rad / 6.7e-7 m/s; zero-order hold ending at the stamps 3.5e-4 rad / 6.9e-4 m/s; the hold with the stamps half a sample later 7.7e-8 rad / 5.2e-7 m/s |

So the port with its hold is right only with the samples moved half a sample later than instantaneous stamps
(`report/exposure.md` 15): `PRETD = -0.499 ms` for Aria's imu-right (and -2.5 ms for TUM-VI's 200 Hz IMU).

## 4. Measurements (current default: Aria profile, start rule VIARULE=1)

Configurations (`out/jobs/pr_campaign.sh`): **P0** `PREINT=0`; **P1** `PREINT=1` on the converter's segments;
**Z** `PREINT=1 PRESEG=zoh IMURAW=phdir PRETD=-0.499` (RC on the raw samples, its hold, the convention
it needs); **Z0** the same without the shift (VI-BA's use of the factory offsets); **T0** `PREINT=0 IMURAW=phdir`
(today's integrator on segments cut again from the raw samples: control); **Tp** `PREINT=0 IMURAW=phdir
PRETD=+0.499` (today's integrator reading the samples half a sample early, as Z0 does).

**Turn test** (`out/jobs/st2_tt.sh <tag> aria VIARULE=1 ST2BIN=out/jobs/pr_bin_srif_pre_v1`; tables
`out/jobs/st2_tt_PR*.txt`; paired `out/jobs/pr_ttpair.py`):

| | mean abs error (deg) | S / N clips | per turn A / B | paired against P0: signed, abs (deg) |
|---|---|---|---|---|
| P0 | 0.184 | 0.186 / 0.176 | +0.120 / +0.022 | (equals the stored default ST2an6) |
| T0 | 0.184 | 0.186 / 0.179 | +0.119 / +0.021 | +0.002 +- 0.004, +0.000 +- 0.004 |
| P1 | 0.186 | 0.187 / 0.180 | +0.122 / +0.023 | -0.003 +- 0.003, +0.002 +- 0.003 |
| Z | 0.186 | 0.190 / 0.174 | +0.125 / +0.024 | -0.001 +- 0.004, +0.002 +- 0.004 |
| Z0 | 0.197 | 0.205 / 0.174 | +0.126 / -0.008 | -0.010 +- 0.009, +0.013 +- 0.009 |
| Tp | 0.197 | 0.206 / 0.172 | +0.123 / -0.012 | -0.013 +- 0.009, +0.013 +- 0.009 |

(Z0 against Z: +0.011 +- 0.009 deg.) Second rounding samples (`ROWCHUNKS=0`): P0R 0.190 (paired against P0 +0.007 +-
0.003), P1R 0.186, ZR 0.190.

**Rate test** (`tools/ratetest.sh PR<conf> BIN=out/jobs/st2_wrap.sh ST2BIN=... ST2PROF=aria VIA=10 VIAT=5 VIAFIT=5
VIARULE=1 CMP=PRP0`; tables `out/jobs/sr_tt_PR*.txt`), mean heading-change error per minute (deg/min) and paired
difference to P0:

| | S (20) | L (3) | D (4) | N (8) | B (8) |
|---|---|---|---|---|---|
| P0 | +0.193 +- 0.071 | +0.178 | +0.155 | +0.068 +- 0.133 | +0.055 +- 0.088 |
| P1 | +0.200; paired +0.007 +- 0.013 | +0.195; +0.016 +- 0.019 | +0.153; -0.002 +- 0.027 | +0.044; -0.024 +- 0.016 | +0.065; +0.010 +- 0.011 |
| Z | +0.208; +0.015 +- 0.023 | +0.195; +0.017 +- 0.034 | +0.131; -0.024 +- 0.012 | +0.053; -0.015 +- 0.019 | +0.062; +0.007 +- 0.008 |
| Tp | +0.219 (19: one clip ran away, sequence_3_18 s1, +40 deg); -0.006 +- 0.014 | +0.178; -0.000 +- 0.025 | +0.125; -0.030 +- 0.059 | +0.106; +0.038 +- 0.032 | +0.061; +0.006 +- 0.010 |

Second rounding samples, paired against P0 (S / L / D / N / B): P0R +0.012 +- 0.016 / -0.004 / +0.002 / +0.003 /
+0.018 +- 0.010; P1R -0.013 +- 0.016 / +0.007 / +0.004 / -0.032 +- 0.027 / +0.009; ZR +0.011 +- 0.016 / +0.010 / -0.021
/ -0.013 / +0.002. Everything within the rounding scatter.

**Time per frame** (mean over the 28 turn-test clips, 2 threads, machine shared): P0 34.2, T0 35.2, P1 37.5, Z 37.8,
Z0 37.9, Tp 38.5 ms.

**Full length** (`out/jobs/pr_full.list`, `pr_full_z.list`; summary `out/jobs/pr_summ.py`; scores `srif/score.sh`,
`out/jobs/pr_score_<tag>.out`). 5 s window error (%) and ATE (m); the four training recordings with the benchmark's
control-point score:

| recording | P0: 5 s %, ATE | P1 | Z | 
|---|---|---|---|
| R_01_easy | 0.31, 0.063 | 0.30, 0.059 | 0.31, 0.056 |
| R_02_easy | 0.56, 0.110 | 0.56, 0.104 | 0.57, 0.098 |
| R_03_easy | 0.31, 0.051 | 0.31, 0.046 | 0.30, 0.044 |
| R_04_medium | 0.51, 0.265 | 0.51, 0.273 | 0.51, 0.288 |
| R_05_medium | 0.47, 0.212 | 0.47, 0.202 | 0.47, 0.193 |
| R_06_medium | 0.62, 0.602 | 0.61, 0.569 | 0.61, 0.565 |
| R_07_medium | 0.65, 0.654 | 0.64, 0.669 | 0.65, 0.757 |
| mean 5 s, R_01..R_07 | 0.490 | 0.486 | 0.489 |
| TUM-VI room1 / corridor1 / outdoors4, ATE | 0.030 / 0.205 / 0.911 | 0.031 / 0.203 / 0.945 | 0.030 / 0.194 / 0.817 |

| score (two samples: `ROWCHUNKS=0` the second) | P0 | P1 | Z |
|---|---|---|---|
| R_12_10cp | 74.1 / 74.3 | 74.5 | 75.3 / 74.0 |
| sequence_1_19 | 93.3 / 94.2 | 93.0 | 93.7 / 96.1 |
| sequence_2_11 | 60.5 / 62.9 | 62.8 | 66.0 / 63.8 |
| sequence_4_11 | 56.3 / 55.1 | 56.2 | 56.5 / 58.9 |
| mean | 71.0 / 71.6 | 71.6 | 72.9 / 73.2 |

Controls (`out/jobs/pr_chain5.sh`): P1, second sample: 73.5 / 95.2 / 61.8 / 54.9, mean 71.3; **T0** (today's
integrator, segments cut again from the raw samples, `IMURAW`, no hold): 71.9 / 94.7 / 70.6 / 57.3, mean **73.6**.
So the +1.7 of Z over P0 is not the hold: today's integrator on the raw-cut segments scores the same (73.6). [reading]
The raw cut and the tracks file's segments are equal to rounding, so this is the spread of full-length scores,
dominated by sequence_2_11 (60.5 / 62.9 / 61.8 / 62.8 / 63.8 / 66.0 / 70.6 over seven nearly identical
configurations): about +-2 points on the mean of four recordings. The integrator gives parity at full length.


## 5. Calibration options of the port

| option (RC / VI-BA) | in our filter | what a state would need |
|---|---|---|
| gyro / accelerometer bias | states (navigation) | - (used: the bias Jacobians of the port feed the transition) |
| gyro scale + non-orthogonality (3 + 6) | `gm`: `I + Dg`, 9 entries | equivalent to first order (Dg_ii = d(1/s_i), Dg_ij = -dN_ij); the sensitivity stays the midpoint recursion's |
| accelerometer scale + non-orthogonality (3 + 3) | `am`: `I + Da`, 6 entries | as above |
| reference time offset `td`, gyro-accelerometer offset `ta` | `td`, `ta` (with `IMURAW`) | the port's own columns could replace the midpoint recursion's (not done) |
| gyro g-sensitivity (3 x 3) | none | 9 columns in `calx.rs` (prior: VI-BA's turn-on sigma, walk), `MIC` 17 -> 26, the port's Jacobian columns (`gyro_g_sensitivity`) mapped as the bias columns; physically 0.1 deg/s/g class for MEMS gyros: the first one worth trying |
| gyro g^2-sensitivity (3 x 6) | none | as above, 18 columns |
| accelerometer axes offsets (3 x 2, size effect) | none | 6 columns; needs the angular acceleration (the port uses the sample-to-sample rate of the signals) |
| gyro / accelerometer non-linearity (orders 2, 3, ...) | none | 3 columns per order |
| several IMUs | none (one IMU) | the port integrates one IMU; a second (imu-left) would be a second factor with its own extrinsics and offsets |

None wired: each needs a new state block in `calx.rs` (prior, walk, start hold, names), the transition's `G`
widened, and the report of the states; I judged that a project of its own, not a cheap addition. [reading] The
gyro g-sensitivity is the one with a physical case on a head-worn IMU (the specific force is ~1 g along a slowly
changing axis, so a g-sensitivity looks like a slowly varying gyro bias); our gyro bias state absorbs most of it.

## 6. What making the zero-order hold (`PREINT=1 PRESEG=zoh`, half-period shift) the default needs

The user's question, item by item. **[measured]** / **[verified in code]** / **[not checked]**.

1. **The shift** [measured]. Implemented: a fixed shift of all sample times, `PRETD` = minus half the median period
   (-0.499 ms for imu-right on both devices; -2.5 ms for TUM-VI's 200 Hz IMU). Not implemented: cells
   [(t_k-1 + t_k)/2, (t_k + t_k+1)/2] from the actual stamps. It does not matter: on the real stream
   (`out/jobs/pr_endcheck.py`; imu-right's periods 0.951 / 0.998 / 1.046 ms, sd 0.030 ms) the per-interval
   difference between the fixed shift and the actual-stamp cells is 7e-7 rad rms (worst 8e-6) in rotation and
   7.6e-6 m/s rms (worst 1.2e-4) in velocity on sequence_2_11, against a noise of one 0.1 s interval of 5.4e-5 rad
   and 2.5e-4 m/s. For imu-left (0.630 / 0.620 ms) the shift would be per IMU and device; the filter uses only
   imu-right.
2. **Interval ends** [verified in code + measured]. The factor's segments are cut at the sample times (shifted) and
   at the two frame times (`slice_samples`: clipped to [t0, t1], steps shorter than 1 ns dropped), so consecutive
   frame intervals tile exactly (the sum of the dt is the frame interval; no gap, no double count); under the hold
   the cell that contains a frame time is split there and each part carries the sample ending the cell. Against
   our linear interpolation (`pr_endcheck.py`, every 0.1 s interval): rotation 1.4e-6 rad rms, worst 4.4e-6
   (R_02_easy, 60 s) and 1.3e-6 rms, worst 1.9e-5 (sequence_2_11, 300 s, mean rotation 0.09 rad per interval);
   velocity 1.1e-5 / 1.7e-5 m/s rms, worst 1.1e-4 / 3.9e-4 m/s. Against the noise of one interval: 2-3 % rms in
   rotation, 5-7 % in velocity; the worst velocity case reaches 1.6 times the noise of one interval (fast jerky
   motion: hold and linear interpolation differ inside the interval, not only at the ends). Without the shift
   (VI-BA's use of the factory offsets) the same comparison gives 3.3e-4 rad rms (6 times the noise) and 1.3-1.7e-3
   m/s rms.
3. **Accelerometer on its own time base** [verified in code; not implemented]. The converter interpolates the
   accelerometer at the gyro times: a linear interpolation at fraction (offset difference / period) mod 1 = 0.03
   (device A, factory offsets; 0.39 with the corrected offsets of `exposure.md` 15) and 0.46 (device B) between
   two samples. Its amplitude response at 20 Hz is 0.998 at fraction 0.46 (at 5 Hz 0.9999): a smoothing far below
   the noise for head motion. RC's `enum_integration_steps` does take gyro and accelerometer on their own
   time bases (separate `dt_reference_*`, steps cut at both grids), but our raw file has the accelerometer already
   on the gyro times; using it would need a new file from the `.vrs` with the raw stamps (or a reader of the `.vrs`
   in the estimator) and a slicing at both grids. Not cheap here; not done. The corrected accelerometer offsets are
   applied as a pinned `ta` state in the row-time campaign (`exposure.md` 15.5).
4. **Time-offset states** [measured]. Under the hold the sensitivity `G` of `transition_cal` stays the midpoint
   recursion's (derivatives of the linearly interpolated signal), not the hold's piecewise-constant one. The state
   still converges where it should: `td` on R_02_easy (`CAL=r0t0r1t1td`, PROFILE=none, `out/jobs/pr_td.sh`):
   ours +0.004 ms, hold with the shift -0.001 ms, hold without the shift -0.498 ms (sd 0.023): the state absorbs
   exactly the half period, and with the shift the two conventions agree. So the priors and initial values of td /
   ta mean the same instant under both conventions once `PRETD` carries the half period.
5. **Bias and calibration linearisation** [verified in code]. `factor.rs` integrates again at every call of
   `predict` / `transition` (no cache, no first-order bias correction of the mean): the same as today's integrator.
   The bias Jacobians of the port enter only the transition. Nothing to compare during the start; the price is the
   time per frame (item 8).
6. **Noise** [measured on synthetic motion]: covariance traces within 1-2 % of the midpoint rule's (unit test). The
   port gives one variance per sample (noise density^2 / the longest segment of the interval): a sample cut into two
   by a frame time keeps its full weight split by length, where ours gives each piece the variance of its own length.
   The difference over a 0.1 s interval is the 1-2 % above.
7. **Earth's rotation, Coriolis, the other integrations** [verified in code + unit test]: supported in the factor
   (Earth's rate in the body as part of the gyro bias at the first attitude, with its attitude derivative; Coriolis
   with the first velocity: transition = derivative of prediction with them, 4.9e-10). The row-time model's motion
   table (`rs.rs`, `pls.rs` `seg_b` / `seg_a`) and the tracker's gyro prediction (`srif/track/src/klt.rs`,
   "trapezoid segments": the linearly interpolated value at each middle) both use the converter's convention:
   instantaneous samples. With the hold and its half-period shift they describe the same instants; they differ only
   in the integration rule (item 2: 1e-6 rad).
8. **Builds, time, regression** : f32 builds and runs (`--features f32`, TUM-VI room1, 400 frames, with and without
   `PREINT=1`: ATE 0.006 m both) [measured]; GPU build not checked: `core_pre` with `cuda` would link `srif-gpu`,
   which depends on the package `srif` (core), i.e. two libraries named `srif`; the factor must move into `core`
   to keep the GPU build [reading]. Time per frame +10 % (34.2 -> 37.8 ms on the turn-test clips; full length
   41-48 -> 45-50 ms) [measured]: the port allocates its dynamic 9 x n Jacobians in every step; a fixed-size
   version would remove most of it [not done]. Regression suite: with `PREINT=1` as the default every stored
   reference of `srif/regress.sh` changes (the 300-frame R_01_easy runs, the second calibration set, TUM-VI room1,
   the f32 references); the live comparisons (threads, GPU against CPU) do not depend on it.
9. **Accuracy**: section 4 and below. Parity, nothing more.

## 8. The further calibration fields of the port as states (the deliverable the user wants)

**Conclusions.**
1. **Every field of the port's measurement model is an optional state** of `srif/core_pre` with `PREINT=1`, one `CAL`
   token each, off by default [verified in code]: `gs` (gyro g-sensitivity), `g2` (g^2-sensitivity), `ao`
   (accelerometer axes offsets), `gn`, `an` (gyro / accelerometer scale non-linearity, x^2 and x^3 per axis,
   `CALNLORD`); gyro / accelerometer scale and non-orthogonality are the existing `gm` / `am`, the time offsets the
   existing `td` / `ta`, the biases the navigation state. With all of them off the binary is bit-identical to
   `build/srif_u5` (`PREINT=0`) and to the first `PREINT=1` binary [measured, `sw_bit.sh` prF0 / prF1, prG0 / prG1].
2. **Jacobians** [measured]: the factor's columns on all 45 parameters against central differences of its
   prediction (unit test, rotating-accelerating motion, all fields non-zero): 2e-10 to 5e-10 absolute.
3. **Simulation** (`out/jobs/pr_sims.sh`, `pr_sims.out`; 300 frames, raw samples at 1 ms, stereo, the trajectory
   turning 10 times faster than walking) [measured]: gs recovered (chi2 / n 0.90); g2 and an partly (some
   parameters to 1e-5 / 1e-4, chi2 / n 1.5 / 0.98); gn and ao stay at their priors at that motion and are recovered
   only with fast motion (`SIMROT=50 EXCITE=3`: gn chi2 / n 0.41 with sigmas 5e-5..4e-4 against a prior of 1e-3; ao
   sigma 3 mm against 1 cm). Opening gs with a wide prior costs yaw in the simulation (rms 4.8 -> 19 mrad at
   `CALGS=1e-3`, 10 at 1e-4, 5.4 at 3e-5; the same without any injected error): its gravity-aligned column is a
   second gyro bias.
4. **Real data, 5 minutes of sequence_2_11 and sequence_1_19** (`out/jobs/pr_chain7.sh`, `pr_fields.py`) [measured]:
   nothing diverges; every field stays far inside its prior (largest |value| / prior sigma 0.02-0.36); the ATE of
   the 5-minute pieces moves by -0.009..+0.007 m (0.142 / 0.193 m without fields). Correlations above 0.9 appear
   only within the fields (an: x^2 against x^3 of the same axis -0.92..-0.98; gs against g2 0.88-0.95 when both are
   open); ao correlates 0.7-0.75 with the camera translation extrinsics. an moves most (2-3.5e-4 per m/s^2, 15-25
   sigma): [reading] probably not a non-linearity but a re-parametrisation of the accelerometer scale / bias under
   gravity (worth a look with `am` open). ao after the fix of item 5 (binary v4, `pr_ao_redo.sh`): offsets of 0.03-0.8
   mm (sequence_2_11) and 0.1-1.5 mm (sequence_1_19), sigma 0.07-0.15 mm, ATE 0.142 / 0.188 m. Time per frame (1
   thread): +1 to +6 % per field, about +100 % with all five and `CHK=1`. Frozen binaries: `out/jobs/pr_bin_srif_pre_v3`
   (fields, the real-data runs), `v4` (+ the rate fix; bit-identical to `srif_u5` / to `v1` with the fields off).
5. **Found and fixed** [measured]: with `ao` on, `CHK=1` showed the gyro-matrix columns 30 % off. One cause was the
   port's signal rate on cut cells (CHANGES.md 4, fixed); after the fix the columns of `gm` are still 33 % off with
   `ao` open (`out/jobs/pr_chk.sh`: gs 2e-4, an 2.5e-3, gn 5e-3, ao 0.33): the `gm` / `am` columns come from the midpoint
   recursion, which does not know that the axes-offset term makes the accelerometer depend on the gyro. **Open
   `ao` together with `gm` only after this is fixed** (the gm / am columns from the port's own derivatives, or
   numerically, when ao is on); ao alone, or with the other fields, is consistent (unit test).

**Inventory** (`J`: the factor's columns checked against central differences; `sim`: recovered in the simulation;
`head-worn`: my reading of the identifiability on Aria-like head motion):

| field | RC / VI-BA parametrisation, units | our filter today | core_pre state: token, prior / walk (default) | J | sim | head-worn |
|---|---|---|---|---|---|---|
| gyro bias | 3, rad/s, after the matrix | navigation state bg | (always) | yes (transition test) | - | yes |
| accelerometer bias | 3, m/s^2 | navigation state ba | (always) | yes | - | yes |
| gyro scale (3, increments of 1/s) + non-orthogonality / misalignment (6, unit rows) | VI-BA's model | `gm`: `I + Dg`, 9 entries (first-order equivalent); models/src/imu.rs has VI-BA's own parametrisation (17 entries incl. these) | `gm`: `CALGSC` (1e-3) / `CALNO` (3.49e-3), walks `CALSCRW` 1e-5, `CALNORW` 1e-6 | yes (calx test; CHK 2e-6 alone) | yes (`SIMGM`, earlier) | yes (calibration_thermal.md) |
| accelerometer scale (3) + non-orthogonality (3, upper triangular) | VI-BA's model | `am`: `I + Da`, 6 | `am`: `CALSC`, `CALNO` | yes | yes (`SIMAM`) | weak (gravity dominates) |
| gyro g-sensitivity, 3 x 3 | rad/s per m/s^2, w -= G a_raw | none | `gs`: `CALGS` 1e-3, `CALGSRW` 0 | yes (4e-10) | yes | weak: the column along gravity is a bias; tilt changes separate it |
| gyro g^2-sensitivity, 3 x 6 | rad/s per (m/s^2)^2 on the six products | none | `g2`: `CALG2` 1e-4, `CALG2RW` 0 | yes | partly | poor (correlates with gs) |
| accelerometer axes offsets, 3 x 2 | m (y, z sensing axes relative to x) | none | `ao`: `CALAO` 0.01, `CALAORW` 0 | yes (alone); gm columns off with it (item 5) | only with fast motion | poor (mm offsets need fast rotation) |
| gyro scale non-linearity | per axis coefficients of w^2, w^3 | none | `gn`: `CALGN` 1e-3, `CALGNRW` 0, `CALNLORD` 2 | yes | only with fast motion | poor (head rates up to a few rad/s) |
| accelerometer scale non-linearity | per axis coefficients of a^2, a^3 | none | `an`: `CALAN` 1e-3, `CALANRW` 0 | yes | partly | moves, probably as scale / bias (item 4) |
| reference time offset | s, both signals | `td` (needs raw samples) | `td`: `CALTD` 1e-3, `CALTDRW` 1e-5 | yes (calx test; midpoint G) | yes (`SIMTD`) | yes (section 6 item 4) |
| gyro-accelerometer time offset | s, accelerometer only | `ta` | `ta`: `CALTA` 1e-3, `CALTARW` 1e-5 | yes | yes (`SIMTA`) | yes (exposure.md 15) |
| per-axis time offsets, temperature terms, second IMU | not in the port (`ImuMeasurement` carries a temperature the model does not use) | the thermal mean model `CALMEAN` (calibration_thermal.md); models/src/multi_imu.rs not wired | - | - | - | - |

**How it is wired** [verified in code]: the fields act on every sample (segment) inside the port's compensation; the
pre-integral is computed again at every prediction with the current values (also for the non-linear fields: no
first-order correction); the factor's columns on them are the port's calibration Jacobians of the deltas, mapped as
the bias columns; their current values reach the factor through `pre::factor::set_ext`, written by `CalX::comp`
before every prediction. `calx.rs`: `NIC` = 17 + 45, `CalVals::ext`, `cal_ext`, the tokens, priors and walks,
the report lines. Simulation: `SIMGS ... SIMAN` (`pre::factor::distort`: the inverse of the port's compensation).
Recipe for a new device: `srif/core_pre/README.md`, "Further calibration fields".

**The default question, kept separate** [reading]: (i) `PREINT=1` with all fields off is at parity with today's
integrator (sections 1, 4: turn test, rate test, 5 s windows, full length with two samples, TUM-VI one sample) and
costs 10 % time per frame; (ii) making it the default now gains nothing on Aria and loses the 10 % and the GPU build
(until the factor moves into `srif/core`); the fields are available with `PREINT=1` whenever they are wanted, so the
default can stay `PREINT=0` without losing them. If the user prefers one code path for the experiments with new
devices, `PREINT=1` as the default is safe (bit-neutral fields, parity on every test here).

## 9. Not determined

- The GPU build of `core_pre` (feature `cuda`): not built; `srif-gpu` depends on the package `srif` (core).
- The calibration sensitivity under the hold (G of `transition_cal` from the hold's own derivatives, or the port's
  calibration Jacobians in place of the midpoint recursion): not implemented; the `td` test of section 6 says the
  midpoint G is good enough for convergence.
- The accelerometer on its own time base in the port (raw stamps from the `.vrs`): not done (section 6, item 3).
- Full-length runs of Z0 and Tp (the convention without its shift): dropped for time; the turn and rate tests show
  the convention's effect.
- One sample only: P1 on TUM-VI and R_01..R_07, Z on TUM-VI and R_01..R_07.
- The gm / am columns with `ao` open (section 8 item 5): not fixed.
- The further fields on TUM-VI and with `CHK=1` per field on real data (only gm's columns are in the CHK report:
  `imu_check` knows the blocks Dg, Da, td, ta); the fields' own columns are checked in the unit test only.
- The port's own scale / non-orthogonality parametrisation as separate tokens: not exposed (gm / am cover them to
  first order).
