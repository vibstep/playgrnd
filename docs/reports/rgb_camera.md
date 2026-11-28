# The Aria RGB camera as a third camera of the filter (rolling shutter, own time stamps)

2026-11-26. Copy `srif/core_rgb` (binary `srif_rgb`; results with `out/jobs/rg_bin/v9`, final binary `v10` = v9 plus
comments), scripts and logs `out/jobs/rg_*`, status `out/jobs/rg_status.txt`, figures `report/rgb/`. Everything is
behind `RGB=1`; with it off the binary reproduces `build/srif_u6` bit for bit (section 4.4). Second round (lower rate,
night, set 1; binaries `rg_bin/v11`-`v15`, scripts `out/jobs/rg2_*`): section 9, 2026-11-26/27.

Marks: **[doc]** documented by the maker, **[meas]** measured here, **[der]** derived, **[read]** my reading.

## 1. Conclusions

1. **What the stream is [meas, doc].** A 10 Hz, 1408 x 1408 colour JPEG rolling-shutter camera, triggered with every
   second SLAM frame (its stamp 0.09 ms before that frame's), on the same clock, without drift. The centre row is
   taken **2.55 ms after the stamp** on both pairs of glasses (measured from the images, 0.02 ms; NOT the
   centre-row stamp Aria's page describes, and not the 0 of the factory file); readout 4-5.4 ms
   (5 documented; not settled, item 5). Exposure 2.5-5 ms by day, 14 ms at night (SLAM: 0.08 ms by day), so motion
   blur, not resolution, limits it. It sits 14 mm from the left SLAM camera and looks between the two SLAM cameras:
   **it adds no field of view**, only a third, finer (half size: 305 px focal against 241) look at the same scene.
2. **The model [der, meas in simulation].** No state for the RGB time: an observation of row y is the standard
   observation at the frame's pose moved by the inertial samples to `stamp_rgb - td + (y/H - 1/2) readout`, with exact
   Jacobians on pose, velocity, time offset, readout and the RGB extrinsics (`src/rsc.rs`; unit tests against
   differences). It costs no frame state, and its neglected terms are below 0.02 px for the at most 52.5 ms between
   a frame and its RGB image; in simulation it is consistent (NEES 2.0-2.7) in and out of phase, while ignoring the
   row time or the stamp offset is not (NEES 25-12000). Points made on the RGB image are hosted in the left SLAM
   camera (global shutter, 14 mm away), so no point needs a rolling-shutter host; hosting them in RGB also works
   (simulation and real data). States: RGB extrinsics and focal length (`r2 t2 i2`) are REQUIRED (without them RGB
   hurts: section 6.1); time offset and readout (`tc ro`) are optional states, fixed by default.
3. **Accuracy.** Over seconds nothing changes (error per 5 s window within +-5 % on five recordings). Heading over a
   turn improves: turn test **-15 to -30 %** (0.096 -> 0.080 deg, paired -0.015 +- 0.010; second sample 0.091 ->
   0.068), steady-rate test -15 % (0.200 -> 0.170 deg/min, paired -0.030 +- 0.018); in the clip
   tests following the SLAM points into RGB (o) gives all of it. The official full-length score: **84.9 -> 88.8**
   (mean of 2 x 5 runs), but **almost all of it is one recording, R_12_10cp: 75.0 -> 91.3 (ATE 0.72 -> 0.28 m)** in
   both samples and also out of phase (+10.7); the other four move -2..+4 (mean 87.4 -> 88.2, inside the rounding
   scatter of up to 5-8 points). R_12_10cp's gain needs the points MADE on RGB (o alone: 77.9). **At night RGB as
   observations only loses** (sequence_4_11 81.4 -> 74.7 in both samples; the full front end -1.9; rate test at
   night +0.04 deg/min): the 14 ms exposure blurs the RGB image and its observations are not down-weighted.
   The phase of the filter frames against the RGB frames does not matter (section 6.4).
4. **Cost [meas, loaded machine, one thread].** Full front end (g): **+77 % time per frame** (101 -> 179 ms), from the
   points made on RGB and their observations in both SLAM cameras (11.8 M observations end in the frames against about 5.4 M without RGB on sequence_2_11). RGB as
   observations only (o): +13 % (114 ms). Decoding: 8 ms per image in the prefetch thread.
5. **Timing and calibration recovered [meas].** From a start 2.5 ms off, the filter finds the time offset at
   **-2.56 / -2.54 ms** (glasses A / B) against -2.57 / -2.53 measured from the images: recovered to 0.03 ms. The
   readout comes out 5.36-5.39 ms against 4.1-4.3 ms from the images and 5.0 documented: **not settled** (both
   methods' formal errors are far below the 1 ms disagreement). The RGB rotation against the left SLAM camera is off
   the factory value by 4.5-6.3 mrad (A) and 3.0 mrad (B), stable between recordings; focal -2.0 px on B, -0.05..-1.6
   on A. The RGB position (1-2 mm along the optical axis) is NOT recovered.
6. **Recommendation [read] (first round; superseded by section 9: RGB on Aria as `RGBUSE=3 RGBTRY=100 RGBTEMAX=10`,
   better on set 1).** Keep RGB off by default. If accuracy on loop-rich recordings matters more than 77 %
   more time, g by day; o is the cheap option for heading (clip tests) but must not be used at night as it is.
   Next: weight the RGB observations by exposure / blur (night), scan `RGBW` (residuals say the noise is 1.4 x
   overestimated), cap the RGB candidates (`RGBTRY`) for cost, find what R_12_10cp's RGB points do.
7. **A merge** into `srif/core` touches `rsc.rs` (new), `points.rs`, `linearize.rs`, `slide.rs`, `optimize.rs`,
   `calx.rs`, `cal.rs`, `sim.rs`, `main.rs`, every `Ob` literal, and the front end (`photo/img.rs`, `mod.rs`,
   `track.rs`), all behind `RGB` / `SIMRGB` and bit-identical with them off; `srif/track`: nothing; `srif/vrs`: a reader
   of the RGB records and calibration to replace two Python scripts; `srif/run.sh` / the profile: `RGB=1 RGBTD=-2.5`
   and the `CAL` tokens (section 8).

## 2. The RGB stream: facts

Recordings looked at: sequence_2_11 (glasses A, day), R_12_10cp (A, day, controlled set), sequence_4_11 (A, night),
sequence_3_17 (A, day into dusk), sequence_1_19 (glasses B, overcast / indoors), R_01_easy. Scripts: `rg_meta.py`
(records and calibration of the `.vrs`, no image decoded), `rg_times.py`, `rg_phase.py`,
`rg_rowtrack.py` + `rg_rowfit.py`, `rg_quality.py`, `rg_dct.py`; outputs `out/jobs/rg_*_<seq>.out`.

| fact | value | source |
|---|---|---|
| stream, sensor | `214-1` "camera-rgb", device type ArianeRgb, sensor IMX577 (SLAM: OV7251) | [meas] `.vrs` configuration record |
| image | 1408 x 1408, colour JPEG, 340-460 kB per frame | [meas] |
| rate | 10.000 Hz (period 100.0000 ms, sd 6 us); SLAM 20 Hz | [meas] |
| dropped frames | none in 2_11, 4_11, 1_19, R_12_10cp; sequence_3_17: 7 gaps of 800 ms (8 frames at once) within 35 s near its end, while the SLAM streams lose nothing | [meas] |
| shutter | rolling; readout 5 ms at 1408 x 1408 (16.26 ms at 2880 x 2880); time of a pixel = stamp + (row / H - 1/2) x readout, "the stamp is the centre of exposure of the middle row" | [doc] Aria, "Temporal alignment of sensor data" |
| stamps against the SLAM frames | same clock; the RGB stamp is 0.084-0.092 ms (sd 0.004-0.011 ms) BEFORE the stamp of every second SLAM frame, always the SLAM frame with even `frame_number`; no drift (below 0.02 us/s) | [meas] 5 recordings, both glasses |
| against OUR filter frames | the tracks take every second SLAM frame from 0.3 s after the first one: that is the RGB phase on R_12_10cp and sequence_1_19 (RGB 0.09 ms before the frame) and the OTHER phase on sequence_2_11, 4_11, 3_17, R_01_easy (RGB 50.09 ms before the frame, 49.91 ms after the previous one) | [meas] `rg_phase.py` |
| row time, measured | time grows with the row index of the stored image; **centre row +2.57 +- 0.02 ms (A), +2.53 +- 0.03 ms (B) AFTER the stamp**; first to last row 4.1-4.5 ms (linear fit 4.06 +- 0.11 A, 4.33 +- 0.13 B; outer bands against each other 4.45 / 4.55; band to band from the top 5.5, 4.3, 3.5 on both glasses) | [meas] section 2.1 |
| per-record data | stamp, exposure, gain, temperature, arrival time (5.5-10 ms after the stamp); no readout or row-time field | [meas] |
| exposure, gain | day: median 2.5-3.2 ms (0.3-10 ms), gain 1; glasses B recording: 5.0 ms, gain 4; night: 14.0 ms (the maximum), gain 22. SLAM cameras: day median 0.076 ms, 1_19 1.5 ms, night 14.0 ms gain 15 | [meas] |
| motion blur (exposure x body rate x focal length) | RGB at half size: median 0.5 px, p90 1.8 px (2_11); 1.3 / 3.0 px (1_19). SLAM: 0.01 / 0.18 px (2_11), 0.3 / 1.1 px (1_19). In angle: RGB 1.6 mrad median (2_11), SLAM 0.06 mrad | [meas] `rg_quality.py` |
| rolling-shutter skew over the readout | median 3.7 mrad = 2.3 px at full size, p90 6 px, p99 11 px (body rate median 0.74, p99 3.7 rad/s) | [der] from the gyroscope |
| factory calibration (in the `.vrs`) | Fisheye624, f 609.6 px (A), 608.1 (B), valid radius 707.5 px = 56.6 deg off axis (SLAM: 78 deg); time offset 0; no readout value | [meas] |
| geometry | RGB centre 13.9 mm from the left SLAM camera, 125 mm from the right one; its axis 38.3 / 37.3 deg from the SLAM axes (which are 75 deg apart): it looks between them | [der] factory calibration |
| overlap | every direction of the RGB image circle is seen by at least one SLAM camera; 75 % by the left, 75 % by the right, 50 % by both. **The RGB camera adds no field of view.** | [der] |
| resolution | centre: RGB 10.6 px/deg (5.3 at half size), SLAM 4.2 px/deg | [der] |
| decoding | our `srif-vrs` binding hands out the JPEG; the luminance plane at half size straight from libjpeg-turbo's reduced inverse DCT equals 2 x 2 block means of the full decoding to 0.002 px (rms difference 0.3 grey levels); decoding + pyramid 7-8 ms per image in the estimator (loaded machine, background thread) | [meas] `rg_dct.py`, estimator log |

### 2.1 The row time measured from the images

Method (`rg_rowtrack.py`, `rg_rowfit.py`): corners matched between consecutive RGB frames (about 400 per pair, all
pairs of a recording); per band of rows the rotation between the two frames from the essential matrix of the band's
matches, compared with the gyroscope's rotation between the two stamps. If a band is taken s after its stamp the two
differ by `w1 s(y1) - R01' w0 s(y0)` (+ bias): s per band, and `s = a + r (row / H - 1/2)`, are fitted over the whole
recording (about 20000 band rotations). Controls: the same along the COLUMNS (must give no slope), and the same on
the global-shutter left SLAM camera (must give zero for both).

| | centre a (ms) | first to last r (ms) | control: along the columns (ms) |
|---|---|---|---|
| RGB, glasses A (sequence_2_11) | +2.57 +- 0.02 | +4.06 +- 0.11 (halves of the recording 3.4 / 4.6) | -0.15 +- 0.13 |
| RGB, glasses B (sequence_1_19) | +2.53 +- 0.03 | +4.33 +- 0.13 (halves 4.2 / 4.5) | +0.02 +- 0.16 |
| left SLAM, global shutter (sequence_2_11) | +0.06 +- 0.10 | +0.72 +- 0.36 | -0.79 +- 0.42 |

- **Direction [meas]:** row 0 of the stored image is read first on both glasses.
- **Where the stamp is [meas]:** the centre row is 2.55 ms after the stamp, the same on both glasses, 100 formal
  standard deviations from zero, and the global-shutter control gives 0.06 +- 0.10 ms with the same gyroscope samples.
  So the stamp is close to the FIRST row's time, not the centre row's as Aria's page says. In the convention of
  VI-BA (`time = stamp + readout x (row / H - 1/2) - offset`) this is offset = -2.5 ms. The factory calibration inside the `.vrs` has 0.
- **Readout time [meas, weak]:** 4.1-4.5 ms depending on how the bands are combined, against the documented 5.0. The
  band-to-band slope is not uniform (5.5, 4.3, 3.5 ms per image height from the top, the same pattern on both
  glasses), which a sensor does not do: I read it as a systematic effect of the method (the lower bands see the
  near ground) of about +-0.7 ms. The estimator's own state says 5.3 ms (section 6.5: 5.36-5.39 ms from a wrong start). **Not determined better
  than 4-5.3 ms; 5.0 is kept.**
- [read] On the SLAM control the short-exposure half of the pairs shows a row slope of 3.6 +- 0.8 ms: this is the
  parasitic-light row time of `report/exposure.md`, seen here by an independent method.

## 3. Design note

### 3.1 The time model and how it enters the filter

`t(row) = stamp_rgb - td + (row / H - 1/2) x readout` [doc; VI-BA: `dtSec = readout x (row / H - 0.5) -
timeOffsetSec_Dev_Camera`], with td = -2.5 ms and readout = 5 ms from section 2. Against the filter frame the image
goes with: `tau = (stamp_rgb - stamp_frame) - td + rf x readout`, rf = row / H - 1/2. tau is in [-0.1, +4.9] ms when
the frames have the RGB phase and in [-50.1, -45.1] ms when they have the other one.

Three ways to give the filter the body's pose at frame + tau:

| | what it is | cost | error |
|---|---|---|---|
| **(a) chosen** | the frame's state moved by the inertial samples around its stamp (the table of `rs.rs`): `R(tau) = R Rm`, `p(tau) = p + v tau + g tau^2/2 + R Pm`; residual AT the moved pose; Jacobians on pose, velocity, time states | no state; 3 more local columns (velocity) per frame seen by RGB; a table per frame (the samples are there); the general (non-SIMD) path for these observations | gyro noise over 50 ms: 2e-5 rad = 0.007 px; gyro bias error 1e-4..1e-3 rad/s: 0.002-0.015 px; accelerometer bias error 0.05 m/s^2: 0.06 mm; velocity error 0.01 m/s: 0.5 mm = 0.15 px at 1 m, which is why the velocity is in the Jacobian [der] |
| (b) RGB frames as filter frames | a 15-state frame at every RGB stamp, tied by an inertial factor | other phase: twice the frames in the window (the dense part grows by 2-4 x); RGB phase: a frame 0.09 ms from another one (degenerate factor); the row time still needs (a) | the same information as (a): the inertial factor IS the propagation |
| (c) interpolation between the two neighbouring frame states | pose from two frames, no inertial data | 2 x 6 columns per observation, couples neighbouring frames | linear in time over 100 ms: a T^2 / 8 = 2.5 mm at 2 m/s^2 and 6 mrad = 2 px at 5 rad/s^2: unusable for a head; pointless when the samples are there |

(a) is also what VI-BA does (`RollingShutterData`: the inertial samples around the rig time, the factor at the moved
pose, velocity Jacobian `-dt R`, the time derivative taken numerically; here it is analytic). VI-BA's rig time is the
SLAM stamp with the RGB image in phase, so its dt is a few ms; ours reaches 50 ms, which is why (i) the motion is the
integrated samples, not rate x time (the second-order terms at 50 ms are 4 mm and 6 mrad), and (ii) the residual is
evaluated at the moved pose instead of being a shift of the measurement as the parasitic-light model of `pls.rs`
does for its 0-3 ms (at 50 ms the shift's Jacobians on the point and the pose would be wrong by the motion in
between).

**When the choice would change [der]:** (a)'s unmodelled terms grow as bias error x tau (attitude) and x tau^2 / 2
(position): they reach 0.1 px at tau ~ 0.15 s (accelerometer bias 0.05 m/s^2 at 1 m) and ~ 0.3-0.6 s (gyroscope bias
5e-4..1e-3 rad/s). With frames every 100 ms tau never exceeds 52.5 ms. (b) becomes the right model if the filter's
frames were sparser than about 4 Hz, or if the RGB camera had to carry the estimate alone through a stretch (then its
times deserve their own states and biases Jacobians). The simulations confirm that 50 ms costs nothing measurable
(section 5).

Causality: with the RGB phase the last row is taken 4.9 ms after the frame's stamp, so the frame can be processed
5 ms + inertial latency after its stamp (the tables reach 10 ms past the stamp). With the other phase the image is
49.9 ms old when the frame arrives.

### 3.2 Where the points of the RGB camera live

- SLAM-hosted points followed into the RGB image: an RGB observation is an observation like any other at its row time.
- Points made on the RGB image (template there): the estimator hosts a point in the camera of its first
  observation. The front end finds the point in the left SLAM image of the same frame (14 mm away, same content) and
  gives THAT observation first. So **no point is hosted in a rolling-shutter image**, the host is a global-shutter
  pixel at the frame's stamp, and the question "at what time is the host" does not arise (`RGBHOST=0`, default).
- A true rolling-shutter host is implemented as well (`RGBHOST=1`, and it is what the simulations run): the point's
  origin is the camera's NOMINAL position at the host frame's stamp and its chart the camera's attitude at the row
  time; the host frame's own observation is then an ordinary observation at its row time, with a residual of the
  size of the parallax of the body's motion over tau (zero for a far point). Nothing of the host depends on a row
  time: the origin of a point is a choice of coordinates, not a measurement, so VI-BA's separate
  "rolling-shutter host factor" is not needed. [der; consistent in simulation, section 5]
- Corner tracks on the RGB image (`srif/track`): not done. The photometric front end already fills the RGB image
  (230 points per frame); the tracker would need the rolling-shutter prediction for its matching and outlier tests.

### 3.3 Calibration states

| state | token | prior | why |
|---|---|---|---|
| rotation, position of RGB in the body | `r2`, `t2` | 5 mrad, 1 mm (`CALROT2`, `CALTR2`) | the factory values are off by 5 mrad about the image's x axis against the left SLAM camera on both recordings of glasses A (section 6.5) |
| focal length | `i2` (with `CALINT=f`) | as `i0 i1` | -0.6 to -2.1 px found; without it the in-phase recording lost accuracy (section 6.1) |
| time offset | `tc` | 2 ms, walk 1e-3 ms/sqrt(s) | VI-BA: 10 ms turn-on, walk 1e-5 s/sqrt(s); here the value is known to 0.05 ms from section 2.1, so it is FIXED by default |
| readout time | `ro` | 0.5 ms | fixed by default at 5 ms |

Safe start: the RGB states open with the other calibration states (`CALHOLD`, `CALOPEN=60`: a tenth of the prior at
first, the rest over 60 s). A run that starts from the factory values therefore has RGB observations that are wrong
by up to 1.5 px for its first tens of seconds. For short runs (the clip tests) the factory file is corrected with
the end values of a run on ANOTHER recording of the same glasses (`rg_calfix.py`; the correction is stable between
recordings, section 6.5): this is what a product would store per device.
Glasses flex: RGB sits next to the left SLAM camera on the same rim; a flex of the frame moves both together against
the right camera. The states are independent here (r0, r2 each with its walk); tying r2 to r0 with a tight relative
prior would be the next refinement (not done).

### 3.4 Photometric model

- Grey conversion: the luminance plane of the JPEG (it is what the decoder computes first; no colour conversion, no
  chroma). At half size (704 x 704, focal 305 px) a pixel is 3.3 mrad against 4.1 mrad for the SLAM cameras: the
  cross-camera templates work with the existing affine warp and nothing else changes. Full size would give 1.6 mrad
  pixels, but the median motion blur is already 1.6 mrad (section 2), and the decoding is 1.3 x dearer.
- Exposure, gain, vignetting, tone curve: the alignment is on zero-mean normalized patches of 9 x 9 pixels; a gain
  and an offset per patch absorb all of them to first order. The JPEG is gamma-encoded and sharpened by the device's
  processing; the residuals of the RGB observations are smaller than those of the SLAM cameras by day (section 6.6), so no
  further model was needed by day (at night it is: section 6.3).
- The parasitic-light row-time model (`pls.rs`) does not apply: it describes light collected by the storage node of a
  GLOBAL-shutter pixel while it waits for its row to be read, which matters when the exposure (0.02-0.1 ms in the
  sun) is short against the wait. A rolling-shutter sensor has no storage wait: every row is exposed just before it
  is read, and that row time is the model of this note. The RGB exposure (2.5 ms by day) makes motion blur its
  defect instead, symmetric about the centre of exposure, which is what the stamp refers to.
- Weight: the noise of an RGB observation is taken as that of a SLAM observation in pixels OF THE IMAGE AS USED
  (`RGBW=1`), i.e. 1.26 x the weight in ideal coordinates.

### 3.5 Cost budget

Measured on the full-length runs (one estimator thread, machine shared with other agents' runs at a load of 15-20, so
+-10 % between runs of the same configuration; section 6.3 has every run) [meas]:

| configuration | time per frame (mean, ms) | solve / slide (ms, sequence_2_11) | observations ending in the frames (sequence_2_11) |
|---|---|---|---|
| baseline (10 runs) | 101 (90-109) | 77 / 28 | (SLAM only) |
| RGB, default front end `RGBUSE=3` (g, 10 runs) | 179 (169-196): **+77 %** | 142 / 45 | 11.8 M (RGB 3.1 M) |
| RGB as observations only `RGBUSE=1` (o) | 114 (100-122, 10 runs): **+13 %** | 77 / 23 | 6.8 M (RGB 1.4 M) |
| points made on RGB only `RGBUSE=2` (h, 2 runs) | 156: +50 % | 122 / 38 | 10.6 M (RGB 1.7 M) |

- The cost of g and h is the points MADE on the RGB image: each brings its observations in both SLAM cameras
  (300 per frame) on top of its 160 RGB observations, and their creation tries 70-320 candidates per frame (1500 on
  the night recording) for 15-21 points; `RGBTRY` caps that (not tuned). Following the SLAM points into RGB (o) adds
  140-165 observations per frame and little time.
- Decoding the JPEG (luminance at half size) and its pyramid: 7-8 ms per image in the prefetch thread, i.e. outside
  the frame time; about 8 % of one core at 10 Hz.
- The estimator's general (non-SIMD) path is used for the rolling-shutter observations, and they carry three more
  local columns (velocity) per frame; the inertial tables are rebuilt before every solve and slide (they are small:
  the samples within +-52.5 ms of a frame).

## 4. Implementation (`srif/core_rgb`)

### 4.1 Estimator

New file `src/rsc.rs` (model, set-up, simulation hooks, unit tests). An observation carries its row fraction
(`Ob::rf`; `NORS` = not a rolling-shutter observation) and its frame; `Win::obs_res_at` branches to
`Win::obs_res_rs`, which evaluates the standard residual with, for this one observation, the frame's position
`p + v tau + g tau^2 / 2`, the camera rotation `Rm Rc` and the camera position `Pm + Rm tc` (`Win::rs_eff`), and adds
the Jacobians on the velocity (`tau x` the position columns), on tau (`Pi Rc' (-w x y - rho v_b)`: the image
velocity; time offset: minus it; readout: rf times it) and on the camera position. `linearize.rs` / `slide.rs`
carry three more local columns per frame (velocity) and the two time-state columns. States: section 3.3.

Two errors found and corrected on the way [meas]: the solver's step and the dense deviation were applied to the time
states only when intrinsic or inertial calibration states were on too (always true on recordings, false in a
simulation with `CAL=tc` alone, where the state then never moved, or ran away): `rg_patch_p7.py`, `rg_patch_p9.py`.
The system check (`CHK=1`) now covers these states: columns of the normal equations against differences of the
gradient agree to 0.2-0.7 %.

### 4.2 Front end

`photo/img.rs`: luminance of the JPEG at 1/2 size (libjpeg-turbo through the existing `srif-vrs` link), pyramid,
in the prefetch thread. `photo/track.rs`: the RGB image as a third image: SLAM points followed into it once their
distance is known (`RGBUSE` bit 1), points made on it and searched in the left (required) and right SLAM images
(bit 2), prediction at the row time of the predicted place (`View::rs_nav`), cross-camera search with the body's
motion between the two cameras' times (`View::stereo_init_c`). Candidates whose direction the left SLAM camera
does not see (a quarter of the RGB circle) are dropped first.

### 4.3 Unit tests

`rsc::tests` (3 tests; all 39 tests of the library pass on the final sources, `out/jobs/rg_v10.out`): the residual equals the standard residual at the explicitly moved pose; every
Jacobian (point, position, attitude, velocity, host, time offset, readout, camera rotation, camera position) against
central differences at tau = -50.1 ms and +0.4 ms, with and without the fisheye model, hosted or not; the neglected
bias terms are below their bound.

### 4.4 With the switches off

`out/jobs/rg_bit3.sh <binary>` against `build/srif_u6`, 300 frames: R_01_easy with the default profile, R_01_easy
with `PROFILE=none`, sequence_2_11 with the candidate configuration: trajectory (without the wall-time column),
observation log and log lines identical for v1, v4, v5, v7, v8, v9 and v10 (`out/jobs/rg_bit.out`, 21 lines "same"; v10 checked after the default profile changed on 2026-11-26, both binaries under the same profile).

## 5. Simulation

`srif_rgb sim` with `SIMRGB=1`: camera 2 of the simulation is a rolling-shutter camera whose image is stamped
`SIMRGBDT` after the frame (0: in phase; -50 ms: the other phase), true time offset `SIMRGBTD`, true readout
`SIMRGBRO`; its points are hosted in it (the simulated cameras share no point: the rolling-shutter host). 300 frames
at 10 Hz, 150 points, noise 0.3 px, body rate 0.78 rad/s rms, speed 2.9 m/s rms, 6 seeds; rms error over the seeds and
mean NEES (3 if consistent). `out/jobs/rg_sim.sh`, lists `rg_simD1/D2/D2b/D3.list`, outputs `rg_simD*.out`.

**Three cameras, one of them rolling (D1, D3):**

| configuration | position (m) | attitude (mrad) | NEES position / attitude |
|---|---|---|---|
| camera 2 a global-shutter camera at the stamp (reference) | 0.029 | 0.89 | 2.5 / 3.5 |
| rolling, in phase, the model | 0.022 | 0.58 | 2.0 / 2.2 |
| rolling, 50 ms out of phase, the model | 0.023 | 0.68 | 2.0 / 2.5 |
| the same without the velocity columns | 0.024 | 0.70 | 2.1 / 2.6 |
| in phase, row time ignored (one time per image) | 0.106 | 2.88 | 25 / 32 |
| out of phase, row time ignored | 0.109 | 3.01 | 26 / 35 |
| out of phase, stamp offset ignored (image taken at the frame) | 0.95 | 36.4 | 5800 / 12000 |
| true offset 3 ms and readout 7 ms, filter at 0 and 5 ms, not states | 0.048 | 1.48 | 20 / 35 |
| the same, `tc` and `ro` states (priors 5 ms, 2 ms) | 0.024 | 0.71 | 2.0 / 2.7 |

**The RGB camera alone (D2, D2b)** - where the prediction is clean: an estimator that ignores an offset dt between
image and state estimates the attitude of the body at the image's time, so its attitude error is the body's rotation
over dt, rms rate x dt [der]:

| configuration | attitude error (mrad) | excess over the model, in quadrature | predicted: rotation over dt | position (m) |
|---|---|---|---|---|
| the model, in phase / out of phase | 1.85 / 2.36 | | | 0.065 / 0.090 |
| offset 3 ms not corrected | 3.17 | 2.6 | 2.35 | 0.138 |
| stamp offset 25 ms ignored | 24.7 | 24.6 | 19.5 | 1.21 |
| stamp offset 50 ms ignored | 53.2 | 53.2 | 39.1 | 2.62 |
| row time ignored (in phase) | 3.08 | 2.5 | (shear, see below) | 0.099 |

- The attitude bias is the predicted rotation within 10-35 %, and linear in dt [meas]. The position error is NOT the
  displacement v dt (0.009 / 0.07 / 0.14 m): it is 15-18 times larger and also linear in dt. [read] The attitude
  bias tilts gravity, and the accelerometer turns that into position; I did not derive that factor.
- Row time ignored: per frame the image is sheared by rate x readout x (row fraction); half of a shear is a
  rotation about the optical axis, 0.5 x 0.78 rad/s x 5 ms x (focal / height = 0.4) = 0.8 mrad rms per frame [der].
  The measured excess is 2.5 mrad with an inconsistent filter (NEES 5-9 alone, 25-32 with the other cameras): the
  size is right to a factor 3, the accumulation along the path is not something I can predict in closed form.
- **Recovery of the states [meas]:** true offset 3 ms, readout 7 ms; start 0 and 5 ms; priors 5 and 2 ms:

| | tc estimate (ms), rms error, formal sigma | ro estimate (ms), rms error, formal sigma |
|---|---|---|
| RGB alone, tc only | 3.065, 0.26, 0.17 | |
| RGB alone, ro only | | 6.97, 0.22, 0.25 |
| RGB alone, both, out of phase | 3.060, 0.26, 0.17 | 6.97, 0.15, 0.26 |
| three cameras, in phase | 3.059, 0.086, 0.085 | 7.04, 0.11, 0.17 |
| three cameras, out of phase | 3.056, 0.083, 0.085 | 7.04, 0.10, 0.18 |

  With the SLAM cameras present the formal sigma of the time offset is right (ratio 1.0); alone it is optimistic by
  1.5 (6 seeds).
- **Consistency:** NEES 2.0-2.7 with the model in every configuration, including the rolling-shutter host and the
  open time states (3 if consistent; the reference without rolling shutter has 2.5 / 3.5).

## 6. Real data

Configuration of every run: the baseline of the task, `PROFILE=aria VIA=10 VIAT=5 VIAFIT=5 VIARULE=2 PLST0=0.35
PLST01=0.35 PLSEPS=89 PLSEPS1=89 PLSSMEARP=0.8 HIST=1 HISTGATE=20` (through `out/jobs/rg_wrap.sh` with `RGPROF=aria
RGCAND=1`; the profile that became the default at 09:29 on 2026-11-26 holds the same values, so runs before and after
that time have the same switches), one thread, `OBSLOG=/dev/null`, binary `rg_bin/v9` (v10 differs in comments only).
Arms: **b** baseline (RGB off); **g** RGB on with its extrinsics and focal length as states (`CAL+=r2t2i2`), time
offset -2.5 ms and readout 5 ms fixed, default front end (`RGBUSE=3`: SLAM points followed into RGB AND points made on
RGB, these hosted in the left SLAM camera); **o** the same with `RGBUSE=1` (RGB as observations only); **h**
`RGBUSE=2` (points made on RGB only); **H** `RGBHOST=1` (points made on RGB hosted IN the RGB image: the
rolling-shutter host); suffix **R**: the second rounding sample (`ROWCHUNKS=0`). Full-length runs start from the
factory calibration; the clip tests from `rg_cal2` (factory corrected with a run on ANOTHER recording of the same
glasses, section 3.3).

### 6.1 First 1500 frames: what the camera needs (`rg_e0.out`)

| recording (phase) | run | rpe 5 s (m) | rotation per window (deg) | ATE se3 (m) |
|---|---|---|---|---|
| sequence_2_11 (other phase, tau = -50 ms) | b | 0.045 | 0.153 | 0.127 |
| | RGB, no calibration state | 0.050 | 0.176 | 0.126 |
| | RGB, time offset 0 (factory) instead of -2.5 ms | 0.050 | 0.148 | 0.133 |
| | RGB + r2 t2 | 0.046 | 0.160 | 0.125 |
| | RGB + r2 t2 i2 | 0.043 | 0.143 | 0.126 |
| | RGB + r2 t2 i2 tc ro | 0.045 | 0.149 | 0.126 |
| R_12_10cp (in phase, tau = 0..5 ms) | b | 0.108 | 0.140 | 0.150 |
| | RGB, no calibration state | 0.118 | 0.216 | 0.316 |
| | RGB, time offset 0 | 0.116 | 0.195 | 0.180 |
| | RGB + r2 t2 | 0.107 | 0.181 | 0.349 |
| | RGB + r2 t2 i2 | 0.110 | 0.146 | 0.139 |
| | RGB + r2 t2 i2 tc ro | 0.110 | 0.143 | 0.139 |

[meas] Without its extrinsics and focal length as states the RGB camera HURTS (rotation per window +15 to +55 %,
ATE x 2 on R_12_10cp); with them it is neutral over 150 s. With the factory time offset (0) 18 % fewer RGB observations
pass the gates than with -2.5 ms (360 k against 439 k on sequence_2_11): a second, independent sign that -2.5 ms is
right. Hence g = `r2t2i2` with tc, ro fixed.

### 6.2 Clip tests (28 turn clips, 32 spin clips, 43 steady-rate clips; `rg_tests*.sh`, tables `yw_tt_RG*.txt`, `rg_st_*.txt`, `sr_tt_RG*.txt`)

**Turn test** (mean |heading-change error| over the turn, deg; paired difference to b, mean +- standard error;
`rg_ttg.sh`):

| arm | all (28) | A day (16) | A night (4) | B (8) | paired to b (all) |
|---|---|---|---|---|---|
| b | 0.096 | 0.105 | 0.145 | 0.053 | |
| bR (second sample of b) | 0.091 | 0.109 | 0.090 | 0.054 | -0.005 +- 0.011 |
| **g** | **0.080** | 0.095 | 0.092 | 0.045 | **-0.015 +- 0.010** |
| gR | 0.068 | 0.081 | 0.050 | 0.050 | -0.028 +- 0.013 (-0.023 +- 0.014 against bR) |
| g from the factory calibration (g0) | 0.081 | 0.089 | 0.080 | 0.064 | -0.015 +- 0.014 |
| **o** (observations only) | **0.079** | 0.096 | 0.080 | 0.043 | **-0.017 +- 0.011** |
| h (points made on RGB only) | 0.082 | 0.100 | 0.087 | 0.044 | -0.014 +- 0.008 |

[meas] RGB lowers the turn-test error by 15-30 % in every arm and in both rounding samples; most on glasses A at
night, -0.05..-0.10 deg (4 clips: weak), by day -0.005..-0.024, on glasses B -0.003..-0.010 (not significant; B's
error is already half of A's). **Following the SLAM points into RGB (o) gives all of it**; the points made on RGB (h)
give the same, and both together (g) no more. Starting from the factory RGB calibration (g0) gives the same mean
gain; on glasses B it is worse than without RGB (+0.011 +- 0.015).

**Steady-rate test** (mean |heading-change error| per 60 s window, deg/min; `rg_srpair.py`):

| kind | n | b | g | paired |
|---|---|---|---|---|
| S (sunlit, glasses A: 2_11, 2_12, 3_17, 3_18) | 20 | 0.194 | 0.148 | -0.045 +- 0.027 |
| L (the same recordings, shade / indoors) | 3 | 0.130 | 0.147 | +0.017 +- 0.041 |
| D (R_12_10cp: the in-phase recording) | 4 | 0.285 | 0.118 | -0.167 +- 0.075 |
| N (night: 4_10, 4_11) | 8 | 0.231 | 0.270 | +0.039 +- 0.028 |
| B (glasses B: 1_19, 1_20) | 8 | 0.169 | 0.160 | -0.009 +- 0.038 |
| all | 43 | 0.200 | 0.170 | -0.030 +- 0.018 |

[meas] -15 % overall, sunlit -23 %, and the largest gain on R_12_10cp (-60 %, the recording whose full-length score
gains most, section 6.3); at night slightly worse (+0.04 +- 0.03, 8 clips): the night RGB image has 14 ms exposure at
gain 22 (blur, noise). [read] The night result of the turn test (better) and of the rate test (worse) disagree; with
4 and 8 clips neither is decisive.

### 6.3 Full length (`rg_e1/e2/e3/e4/e6.list`, table `out/jobs/rg_tab_all.md` by `rg_tab.py --score`)

Official score of the benchmark (control points, `tools/lamaria_score.py --fill`), its ATE (m), and the error per 5 s
window (m), two rounding samples each (first / second, `ROWCHUNKS=0`), and their mean:

| recording (glasses, phase of our frames) | b score | g score | o score | b ATE | g ATE | o ATE | rpe 5 s b / g / o |
|---|---|---|---|---|---|---|---|
| sequence_2_11 (A, day, other phase) | 89.6 / 94.8 = 92.2 | 95.4 / 92.4 = 93.9 | 92.5 / 90.4 = 91.5 | 0.27 | 0.23 | 0.28 | 0.065 / 0.067 / 0.065 |
| R_12_10cp (A, day, in phase) | 77.4 / 72.5 = **75.0** | 91.0 / 91.5 = **91.3** | 76.8 / 79.0 = 77.9 | 0.72 | **0.28** | 0.59 | 0.074 / 0.071 / 0.074 |
| sequence_1_19 (B, overcast, in phase) | 93.4 / 95.9 = 94.7 | 93.0 / 94.2 = 93.6 | 96.2 / 96.0 = 96.1 | 0.21 | 0.26 | 0.21 | 0.055 / 0.055 / 0.055 |
| sequence_4_11 (A, night, other phase) | 79.8 / 83.0 = 81.4 | 81.4 / 77.7 = 79.6 | 74.0 / 75.3 = **74.7** | 0.46 | 0.50 | 0.63 | 0.111 / 0.105 / 0.106 |
| sequence_3_17 (A, day into dusk, other phase) | 83.2 / 79.5 = 81.4 | 86.6 / 84.9 = 85.8 | 85.8 / 84.5 = 85.2 | 0.53 | 0.42 | 0.43 | 0.080 / 0.074 / 0.079 |
| **mean (10 runs)** | **84.9** | **88.8** | 85.1 | 0.44 | 0.34 | 0.43 | |
| mean without R_12_10cp (8 runs) | 87.4 | 88.2 | 86.8 | | | | |

One sample each of the other variants (score; ATE): **h** (RGB points only) 2_11 86.7 (0.36), 1_19 95.6 (0.22), 4_11
81.1 (0.44); **H** (RGB points hosted in the rolling-shutter image) 2_11 91.1 (0.28), 1_19 92.0 (0.29); full-size RGB image
(`RGBLEV=0`) 2_11 93.8 (0.27), 1_19 97.5 (0.18).

[meas]
- **The error per 5 s window does not change** (within +-5 %, both signs; -7 % on 3_17 and -5 % on 4_11 in both
  samples): over seconds the two SLAM cameras already determine the motion, and the RGB camera, which looks where
  they look, adds no new geometry.
- **The official score gains +3.9 on average (84.9 -> 88.8), and almost all of it is R_12_10cp**: +16.3, ATE
  0.72 -> 0.28 m, in both samples (the scatter between the samples there is 5 points). Without R_12_10cp the mean
  moves 87.4 -> 88.2, inside the scatter (up to 5 points between the two samples of one recording). sequence_3_17
  gains in both samples (+4.4); sequence_1_19 and sequence_4_11 lose 1-2 points, within the scatter.
- **R_12_10cp's gain needs the points made on the RGB image** (g), not only the SLAM points followed into it: o gives
  77.9 there. [read] R_12_10cp is the controlled set (repeated loops in one place, the most re-observation of the same
  scene); the RGB points are 15-21 more points per frame with 3 cameras each, i.e. the extra long tracks. I did not
  isolate which of their properties matters.
- **At night o loses 6.7 points in both samples** (74.7 against 81.4; ATE 0.46 -> 0.63), g 1.9 (within the scatter). The
  night RGB image has 14 ms exposure at gain 22: 81 instead of 140-165 SLAM points are followed into it per frame and
  its residuals are the largest of all recordings (0.87-0.98 against 0.64-0.79 by day). [read] A blurred observation
  of a point whose SLAM observations are sharp pulls the point; weighting the RGB observations by the exposure (as the
  photometric smear of `pls.rs` does for the SLAM cameras) would be the remedy; not done.
- Full-size RGB (`RGBLEV=0`) is NOT a better RGB camera with this front end: the cross-camera templates fail at a
  focal ratio of 2.5 (610 against 241 px), only 3-9 SLAM points per frame are followed into the image and no point is
  made on it (all candidates "not found in the left SLAM image"); its scores are baseline-like. Half size (focal 305)
  is the working point.
- Hosting the RGB points in the RGB image (H, the rolling-shutter host) instead of the left SLAM camera works (2_11
  91.1 against g 93.9 / 92.4; no divergence), as the simulations said; it is not better.

### 6.4 Phase of the filter frames against the RGB frames (`rg_e5.sh`, `rg_e7.list`)

The tracks of the filter take every second SLAM frame; which half depends on the recording (section 2). `rgP`
tracks start 0.35 s instead of 0.3 s after the first frame, i.e. take the OTHER half: sequence_2_11 is then in phase
with RGB (tau 0..5 ms) and R_12_10cp out of phase (tau -50 ms).

| recording | frames | b score (ATE) | g score (ATE) | g - b |
|---|---|---|---|---|
| sequence_2_11 | usual (other phase, tau -50 ms), 2 samples | 92.2 (0.27) | 93.9 (0.23) | +1.7 |
| sequence_2_11 | rgP (IN phase, tau 0..5 ms), 2 samples | 91.2 / 94.4 = 92.8 (0.26) | 94.3 / 86.6 = 90.5 (0.29) | -2.3 |
| R_12_10cp | usual (in phase), 2 samples | 75.0 (0.72) | 91.3 (0.28) | +16.3 |
| R_12_10cp | rgP (OTHER phase), 1 sample | 75.2 (0.69) | 85.9 (0.39) | +10.7 |

[meas] **The phase does not decide the gain**: R_12_10cp keeps most of it with its frames 50 ms away from the RGB
images, and sequence_2_11 gains nothing more in phase. The rounding scatter is large here (RGpg / RGpgR differ by 7.7
points). So the model's 50 ms propagation costs nothing measurable, as the simulations predicted (section 5), and the
in-phase tracks are not needed. What makes R_12_10cp special is the recording (controlled set, repeated loops), not
the timing.

### 6.5 Timing and calibration recovered

**Time offset and readout from a wrong start** (`RGfs`: 3000 frames, start 0 ms / 4 ms, priors 5 ms / 2 ms) [meas]:

| | time offset td (ms) | readout (ms) | formal sigma | the image method (section 2.1) | documented |
|---|---|---|---|---|---|
| sequence_2_11 (A, other phase) | **-2.561** | 5.362 | 0.005 / 0.010 | -2.57 +- 0.02 / 4.06 +- 0.11 | readout 5.0 |
| sequence_1_19 (B, in phase) | **-2.542** | 5.392 | 0.005 / 0.010 | -2.53 +- 0.03 / 4.33 +- 0.13 | |
| 1500 frames from the right start (E0): 2_11, R_12_10cp | -2.475, -2.490 | 5.301, 5.323 | | | |

- **The time offset is recovered to 0.01-0.03 ms of the independent image measurement on both pairs of glasses,
  in both phases, from a start 2.5 ms off**. It is the same on both devices (-2.55 +- 0.02 ms): a property of the
  sensor's timing, not of a device. The stamp is the first row's time, and Aria's page (centre row) is wrong for these
  recordings.
- **The readout is NOT settled**: the filter says 5.36-5.39 ms on both devices, the image-band method 4.1-4.3 ms
  with a non-uniform band slope (section 2.1), the documentation 5.0. The formal sigma (0.01 ms) is far below the
  1 ms disagreement between the two methods, so at least one of them has a systematic error I could not find. 5.0 ms
  (fixed) is the default; with the readout free the scores are unchanged over 150 s (E0).

**Extrinsics and focal length** (full-length g runs, end values, from the factory calibration; RGB against the left
SLAM camera; `rg_tab.py`) [meas]:

| | rotation, estimate - factory (mrad, RGB axes) | focal - factory (px) | position - factory (mm, left SLAM axes) |
|---|---|---|---|
| A: 2_11, R_12_10cp, 4_11, 3_17 | (-6.3..-4.5, +0.1..+1.1, +1.1..+1.3) | -0.1, -1.6, -1.4, -0.05 | (-0.4..-0.1, -1.1..+0.5, +0.8..+2.1) |
| B: 1_19 | (-3.0, +2.1, +0.5) | -2.0 | (-0.1, -0.7, +1.9) |

- Rotation: the large component (about the RGB image's x axis, 4.5-6.3 mrad on A, 3.0 on B) is the same on every
  recording of a device (spread 1.9 mrad on A, including the night).
  Its two rounding samples agree to 0.03 mrad.
- Focal length: B -2.0 px; A between -0.05 and -1.6 px: not consistent between the
  recordings of A [meas]; [read] with a 56.6 deg image circle the focal length trades against the distance of the
  points, which a filter without the far field of the SLAM cameras (78 deg) pins less well.
- **Position: not recovered.** The estimate moves the RGB camera 0.8-2.1 mm along the left SLAM camera's optical
  axis on every recording; the prior is 1 mm, so this is the data's pull, but a 2 mm shift of a
  camera 14 mm from another along their common viewing direction is seen only through near points [der], and I do not
  trust it. [read] The cue is likely something else absorbed (focal, the principal point that is not a state, the
  rolling-shutter model); not resolved.

### 6.6 Residuals and the front end

- RGB residuals at the end of the frames (in units of the assumed noise): 0.64-0.79 by day, 0.87-0.98 at night,
  against 1.0-1.2 for the SLAM cameras [meas]. The noise of an RGB observation is overestimated by about 1.4 by day
  (`RGBW=1` takes the SLAM cameras' noise in pixels of the half-size image); weighting by exposure was not tried.
- Per frame (g, by day): 140-165 SLAM points followed into RGB, 15-21 points made on RGB (230 of them tracked, 160
  RGB observations), 70-320 candidates tried; at night 81 followed, 19 made, 1476 candidates tried. A quarter of the
  RGB circle is outside the left SLAM camera's view; candidates there are dropped first (the left observation is
  required for the host).
- Recording sequence_3_17 loses 8 RGB frames at once 7 times near its end (section 2); the filter simply has no RGB
  observation in those frames.

## 7. Not done, not determined

- **The readout time**: 5.36-5.39 ms (filter) against 4.1-4.3 ms (image bands) against 5.0 (documented); not
  resolved (section 6.5). Fixed at 5.0.
- **The RGB position against the left SLAM camera**: the estimate's 1-2 mm along the optical axis is
  not trusted, not explained (section 6.5).
- **Why R_12_10cp gains 16 points** and the other recordings about nothing: shown to need the points made on RGB
  (o does not give it) and not to be the phase (section 6.4) [meas]; what of the scene (repeated loops of a
  controlled set) the RGB points exploit was not isolated.
- **Night**: the RGB observations are not weighted by exposure / blur; o loses there. A weight from the exposure
  (14 ms) and the body rate, or RGB off when the exposure exceeds a bound, is the obvious next step.
- **Weight of an RGB observation**: residuals 0.64-0.79 by day say the assumed noise is 1.4 x too large; `RGBW` was
  not scanned.
- **Cost**: the creation of RGB points (`RGBTRY` caps the candidates per frame) was not tuned; the general
  (non-SIMD) path of `linearize.rs` serves the rolling-shutter observations; no GPU front end for camera 2.
- **Front end**: no search for lost points, realignment or historical keyrigs in the RGB image; corner tracks on RGB
  (`srif/track`) not done; full-size RGB needs scale-aware cross-camera templates (section 6.3).
- **Glasses flex**: r2 is independent of r0; a relative prior between the two cameras on the same rim (14 mm apart)
  was not tried.
- **Inputs**: the RGB records (`RGBCSV`) and calibration (`RGBCAL`) come from `rg_meta.py` / `rg_cal.py`
  (projectaria_tools); a reader in `srif-vrs` is not written. Files exist for the recordings in `out/jobs/rg_data`,
  `rg_cal` (factory) and `rg_cal2` (corrected per device).
- **Statistics**: one sample of h, H and full size per recording; the phase test with two samples on sequence_2_11 and one on R_12_10cp; the night arms of
  the clip tests have 4 / 8 clips.

## 8. What a merge touches

`srif/core` (all behind `RGB=1` / `SIMRGB=1`; bit-identical with them off):

- new: `src/rsc.rs`; `lib.rs` (the module);
- `points.rs`: `Ob::rf`, `Ob::fid`, `ObsJac::{rs, jv, jt, jtc}`, `Win::rs`, the branch at the top of `obs_res_at`,
  `dense_delta` (the time states);
- every `Ob { .. }` literal gets two fields: `hist.rs`, `histsim.rs`, `sim.rs`, `linearize.rs`, `io.rs`,
  `photo/track.rs`, `photo/fe_gpu.rs`;
- `linearize.rs`: `ObsBlks` 5 -> 8 blocks, local columns 9 per frame when the camera is on, the general path for
  rolling-shutter observations in `reduce` and `cost`, velocity / time / camera-position blocks in `obs_blocks_gen`;
- `slide.rs`: columns and right-hand side in `ingest_ob`, `rs_refresh`, no keyrig anchors from these observations;
- `optimize.rs`: `rs_refresh`, the table and frame identifier of new observations, the chart of a point first seen
  by the camera, the step of the time states, the system check;
- `calx.rs`: `CalVals::rs`, `CalX::{cal_rs, rs_ref}`, tokens `tc ro`, `kcam[2]`, summary lines; `cal.rs`: extrinsics
  of camera 2 (`r2 t2`);
- `sim.rs`: the simulated camera; `main.rs`: set-up calls, counters, summary;
- `photo/img.rs` (JPEG luminance, appended), `photo/mod.rs` (options, statistics, the observation log's model for
  camera 2), `photo/track.rs` (camera 2 in `View`, `obs`, `stereo_init_c`, the tracking and creation loops).

`srif/track`: nothing. `srif/vrs`: nothing for the images (`StreamId::RGB` and the JPEG access exist). The RGB
records (`RGBCSV`) and calibration (`RGBCAL`) come from `rg_meta.py` / `rg_cal.py` (projectaria_tools) today; a merge
should add a small reader of the stream's records and of the calibration JSON to `srif-vrs` (new functions, no change
to existing ones), and `srif/run.sh` / the profile would get `RGB=1 RGBTD=-2.5` and the `CAL` tokens, as
`out/jobs/rg_wrap.sh` does now.

## 9. Lower rate, night weighting, set 1 (second round, rg2, 2026-11-26)

Scripts, lists, logs `out/jobs/rg2_*`, status `out/jobs/rg2_status.txt`; core_rgb patched in place (v10 sources kept in
`out/jobs/rg2_src_v10`), binaries `rg_bin/v11` .. `v15` (section 9.8). Configuration of every five-recording run: that of
section 6 (candidate default through `rg_wrap.sh`, one thread, `OBSLOG=/dev/null`), RGB extrinsics and focal as states
(`r2t2i2`), the factory RGB calibration, **time offset fixed at -2.5 ms and readout fixed at 5 ms** (section 9.6 for the
factory offset 0), two rounding samples `a / b` (b: `ROWCHUNKS=0`) where given. Arms: b baseline; o `RGBUSE=1`; g
`RGBUSE=3`; suffix 5 / 25: `RGBSTEP=2` / `4` (5 / 2.5 Hz); B: `RGBBLUR=1` (blur weight, model 1); T: `RGBTRY=100`.

### 9.1 Conclusions

1. **Night: every RGB variant loses on the night recordings, the blur weight included [meas]** - so the camera is now
   switched off there by its exposure: `RGBTEMAX=10` (ms) gives no frame an image exposed longer than 10 ms. All six
   LaMAria night recordings on disk have 99.3-100 % of their RGB images above 10 ms (median at the 14 ms maximum,
   gain 22), the 22 day recordings
   0-6 % above 10 ms (the dim sequence_1_7: 52 %). With it RGB cannot lose at night: the night runs are the runs
   without the camera (on a 300-frame check the trajectory of sequence_4_11 is the baseline's to 1 mm; section 9.5).
   The scored night recordings (official score, baseline 81.4 / 85.0): sequence_4_11 o 74.7, oB 78.8, o5B 75.4, o5
   71.7, g 79.6, gB 78.5, g5 71.2, gT 78.2; sequence_4_10 o 77.9, oB 79.6, o5B 77.0 (one sample). The blur weight
   (oB) is better than plain RGB (o) on all four night recordings (also on the test recordings 4_3, 4_5 by path
   error) but reaches the baseline only on the two test recordings.
2. **Not timing, not the noise level [meas].** With the time offset free at night it settles at -2.62 / -2.59 ms
   (sequence_4_11 / 4_10, 3000 frames), the day value: the stamp is the centre of exposure of the first row whatever
   the exposure (3, 5 and 14 ms looked at). The RGB residuals at small blur are 0.29-0.31 px (day, glasses A), 0.25 px
   (glasses B), 0.33 px (night) in the half-size image, i.e. the assumed noise (0.3 px): the earlier "the noise is
   1.4 x overestimated" (section 6.6) was a unit slip (that number is in camera-0 units, where an RGB pixel is 1.26 x
   smaller). So `RGBW=1` is right; no `RGBW` run was needed (one planned, dropped).
3. **Lower rate [meas].** 5 Hz keeps the gains of g in the clip tests (turn 0.078 deg, rate 0.168 deg/min; g 0.080 /
   0.170; baseline 0.096 / 0.200) and R_12_10cp's score (90.4 against 91.2), but loses on sequence_2_11 in both
   samples (81.2 / 87.2 against 92.2 baseline, 93.9 g), and o at 5 Hz keeps only half of o's turn-test gain (0.088
   against 0.079). 2.5 Hz keeps nothing (turn test o 0.088, g 0.094). The rate is a poor lever: what costs is the
   points made on RGB, and at 5 Hz the front end makes more of them per RGB image (33 against 18.5; at 2.5 Hz 57).
4. **The creation cap `RGBTRY=100` keeps the score [meas]**: g with it, two samples, by day: 94.2 / 87.6 / 91.6 / 84.8
   (2_11, R_12_10cp, 1_19, 3_17) against g's 93.9 / 91.2 / 93.6 / 85.8 and the baseline's 92.2 / 75.0 / 94.7 / 81.3:
   R_12_10cp's gain stays (+12.6 against +16.2), 1_19 drops 2 (B; inside the scatter), points made per RGB frame
   18.5 -> 11.9, candidates tried 70-320 (1476 at night) -> at most 100. Its time: section 9.7.
5. **Recommendation [read, from the numbers above]: RGB on Aria = `RGB=1 RGBUSE=3 RGBTRY=100 RGBTEMAX=10` at 10 Hz,
   CAL `+r2t2i2`, time offset -2.5 ms and readout 5 ms fixed; blur weight off.** Five recordings, run as such
   (gTT, two samples, 9.6): **88.6 against 84.9** (without R_12_10cp 88.8 against 87.4; night 82.2 against 81.4).
   With the factory offset 0 instead: 87.3 (9.6). The cheap alternative is o + `RGBTEMAX=10`
   (cost +13 %, turn test -18 %, score neutral). **Set 1 with the recommendation: better than without RGB** (two
   samples; better on most of the other recordings of set 1, worse on a few; at the factory offset 0 less so; 9.4).
   Cost: +80 % per frame against no RGB (9.7). Switches to port into
   core_gen: `RGBTEMAX` (needed), `RGBTRY` (exists), `RGBSTEP` (exists there as `CAM2_STEP`; keep 1), `RGBDIAG`
   (a diagnostic; useful); `RGBBLUR` / `RGBBLURM` NOT for adoption as they are (isotropic, provisional: 9.3).
6. **The `.vrs` reader replaces the two Python scripts [meas]**: `src/vrs_rgb.rs` (new; only the public API of
   `srif_vrs::Recording`) writes the RGB records and calibration byte for byte as `rg_meta.py` / `rg_cal.py` did on four
   recordings, in 3-6 s per recording (Python: about 60 s), and the estimator uses it when `RGBCAL` / `RGBCSV` are not
   given (bit-identical to the file route, 300-frame checks on two recordings).
7. **Time offset [meas]:** with the factory offset 0 the recommendation scores 1.3 points less on the five recordings
   (5.6 less on sequence_3_17 in both samples) and keeps 6 % fewer RGB observations; on set 1 it is worse too. The
   recommendation uses -2.5 ms (user's final instruction; 9.6 has the history of the instructions).

### 9.2 Lower rate (`RGBSTEP`)

`RGBSTEP=k`: only the stream's images whose index is a multiple of k are given to frames (the others' frames have no
image, as a dropped frame: no decoding, no RGB observation). Full length, official score (`out/jobs/rg2_tab_all.md`,
`rg2_tab.py`):

| recording | b | o | o5 | o25 | g | g5 | g25 | gT (RGBTRY=100) |
|---|---|---|---|---|---|---|---|---|
| sequence_2_11 | 89.6 / 94.8 = 92.2 | 92.5 / 90.4 = 91.5 | 92.5 / 86.1 = 89.3 | 95.0 / 95.2 = 95.1 | 95.4 / 92.4 = 93.9 | 81.2 / 87.2 = 84.2 | 84.5 / 83.5 = 84.0 | 93.6 / 94.9 = 94.2 |
| R_12_10cp | 77.4 / 72.5 = 75.0 | 76.8 / 79.0 = 77.9 | 77.7 / 80.1 = 78.9 | 74.6 / 80.3 = 77.4 | 91.0 / 91.5 = 91.2 | 89.2 / 91.6 = 90.4 | 86.5 / 87.4 = 87.0 | 87.7 / 87.5 = 87.6 |
| sequence_1_19 | 93.4 / 95.9 = 94.7 | 96.2 / 96.0 = 96.1 | 95.2 / 97.7 = 96.5 | 96.5 / 95.9 = 96.2 | 93.0 / 94.2 = 93.6 | 93.1 / 96.6 = 94.8 | 95.7 / 94.9 = 95.3 | 90.6 / 92.6 = 91.6 |
| sequence_4_11 (night) | 79.8 / 83.0 = 81.4 | 74.0 / 75.3 = 74.7 | 71.5 / 71.9 = 71.7 | 79.6 / 71.8 = 75.7 | 81.4 / 77.7 = 79.6 | 73.7 / 68.6 = 71.2 | 73.7 / 84.9 = 79.3 | 73.5 / 83.0 = 78.2 |
| sequence_3_17 | 83.2 / 79.5 = 81.3 | 85.8 / 84.5 = 85.2 | 82.6 / 83.9 = 83.2 | 82.7 / 79.8 = 81.2 | 86.6 / 84.9 = 85.8 | 87.7 / 86.8 = 87.2 | 87.7 / 84.6 = 86.2 | 85.7 / 84.0 = 84.8 |
| **mean** | 84.9 | 85.0 | 83.9 | 85.1 | 88.8 | 85.6 | 86.3 | 87.3 |
| mean, night replaced by the baseline (`RGBTEMAX`) | 84.9 | 86.4 | 85.9 | 86.3 | 89.2 | 87.6 | 86.8 | 87.9 |
| points made on RGB per RGB frame | | 0 | 0 | 0 | 18.5 | 33.4 | 56.6 | 11.9 |

(o25, g25: second samples run at the end, -2.5 ms as their first. The "night replaced" row is arithmetic on the
table, justified by 9.5, not a run; the recommendation itself was run as such: gTT, 9.6.)

Clip tests (`rg2_tests.sh`; mean |heading-change error|; paired difference to b, mean +- standard error):

| arm | turn test, 28 clips (deg) | paired | rate test, 43 clips (deg/min) | paired |
|---|---|---|---|---|
| b (2nd sample bR) | 0.096 (0.091) | | 0.200 | |
| o | 0.079 | -0.017 +- 0.011 | 0.193 | -0.007 +- 0.014 |
| o5 | 0.088 | -0.008 +- 0.013 | 0.186 | -0.014 +- 0.014 |
| o25 | 0.088 | -0.008 +- 0.008 | | |
| g | 0.080 (gR 0.068) | -0.015 +- 0.010 | 0.170 | -0.030 +- 0.018 |
| g5 | 0.078 | -0.018 +- 0.008 | 0.168 | -0.032 +- 0.013 |
| g25 | 0.094 | -0.002 +- 0.021 | | |
| oB (blur weight) | 0.080 | -0.015 +- 0.009 | | |
| g5 + `RGBTEMAX=10` | 0.084 (night clips 0.150: camera off) | -0.012 +- 0.007 | 0.178 (night clips 0.254 against 0.231: camera off, rounding) | -0.022 +- 0.014 |

[meas] The heading gain of o in the turn test needs the full rate; the rate test gains only with points made on RGB
(o is neutral there: -0.007 +- 0.014). [read] The turn test's 4 night clips favour RGB (0.145 -> 0.04-0.10 in every
arm) while the full-length night scores lose; with 4 clips I take the full-length runs as the evidence.

### 9.3 Blur weight and the residuals by blur (`RGBBLUR`, `RGBBLURM`, `RGBDIAG`)

Model 1 (`RGBBLUR=1`): sigma^2 = s0^2 + b^2 / 12, b = exposure x image speed at the observation's row time (px of the
half-size image; image speed from the point's places with the frame moved by the inertial table to tau -+ 0.5 ms, so
rotation and, with a known distance, translation), s0 = SIGPX / RGBW = 0.3 px: the position spread uniformly over the
trail. `RGBDIAG=1` logs the RGB residuals of the newest frames by class of b (b there from the estimator's own
Jacobian on tau). Unweighted runs (o, `RG2oD`, trajectories bit-identical to `RGfo` over the full length):

| class of b (px) | 0-0.5 | 0.5-1 | 1-2 | 2-4 | 4-8 | 8-16 |
|---|---|---|---|---|---|---|
| sequence_2_11 (A, day): rms residual px (share of observations) | 0.31 (55 %) | 0.29 (20 %) | 0.29 (17 %) | 0.29 (8 %) | 0.37 (0.5 %) | - |
| sequence_1_19 (B, gain 4) | 0.26 (18 %) | 0.25 (25 %) | 0.25 (36 %) | 0.27 (19 %) | 0.38 (2 %) | 0.56 (0.1 %) |
| sequence_4_11 (night, 14 ms) | 0.33 (6 %) | 0.33 (14 %) | 0.33 (31 %) | 0.37 (33 %) | 0.45 (14 %) | 0.65 (2 %) |
| sequence_4_11 with model 1 (oB) | 0.36 | 0.40 | 0.49 | 0.65 | 0.88 | 1.22 |

[meas] Without the weight the residuals are flat to b ~ 4 px and then grow (a shape like s0^2 (1 + (b / 5-6 px)^2),
the photometric patch being 5 px wide: model 2, `RGBBLURM=2`, implemented and bit-checked, its full-length runs
dropped after the instruction of 9.6); with model 1 the blurred
observations are no longer fitted and their residuals grow roughly linearly (0.65 px at 2.8, 1.22 at 9.9 px at night),
between model 2 and model 1 (which predicts 0.88 and 2.9 px). [read] Post-fit residuals depend on the weights, so they
do not settle the law; model 1 is an upper bound. Neither model makes RGB safe at night (9.1); by day model 1 is
neutral (oB against o: 90.8 / 75.3 / 97.0 / 81.8 against 91.5 / 77.9 / 96.1 / 85.2). **The weight is isotropic and
therefore provisional**: the user wants the directional form (a 2 x 2 covariance, larger along the image motion), which
the night agent (nt_) builds for the SLAM cameras; it was not added here because the RGB weight is a scalar in more
places than the observation function (the intrinsics blocks `-o.w Gz` in `linearize.rs` and `slide.rs`, `hist.rs`,
`optimize.rs`, the GPU stores; RGB's focal length `i2` is a required state). It is not part of the recommendation.

### 9.4 Set 1 (20 recordings, `out/jobs/s1b_run.sh`)

The S1k configuration of the runner (the candidate default = today's default, `srif_u6`) plus `RGB=1 RGBUSE=3
RGBTRY=100 RGBTEMAX=10`, CAL `+r2t2i2`, readout 5 ms fixed, binary `rg_bin/v15` through `rg_wrap.sh` (factory RGB
calibration of each `.vrs`, side files made for the 8 set-1 recordings that had none), two rounding samples, **2
threads per run** (S1k: 4; the thread count changes the rounding, not the model). Two batches: time offset fixed at
**-2.5 ms (RG2S1g, the recommendation)** and at the factory **0 (RG2S1g0)**, 9.6. Official score of the two
training recordings (`report/set1_scores_v2.md`, regenerated by the runner) [meas]:

| recording | S1k (no RGB) | RGB, -2.5 ms | RGB, 0 ms |
|---|---|---|---|
| sequence_1_19 (training) | 94.6 / 96.1 | 93.2 / 91.7 | 91.2 / 92.4 |
| sequence_1_20 (training) | 66.1 / 68.4 | 84.3 / 84.1 | 79.7 / 66.3 |

(No run diverged.) On the other 18 recordings of set 1 the RGB camera at -2.5 ms is better than S1k on most of
them and worse on a few, in both samples; at the factory 0 less so.

### 9.5 Night: the exposure bound (`RGBTEMAX`)

| | sequence_4_11 (score) | sequence_4_10 (score) | sequence_4_3 (path error, m) | sequence_4_5 (path error, m) |
|---|---|---|---|---|
| baseline (b; K = the set-4 agent's runs) | 79.8 / 83.0 = 81.4 | K 81.1 / 89.0 = 85.0 | K 0.46 / 0.38 | K 1.01 / 1.12 |
| o | 74.0 / 75.3 = 74.7 | 77.9 | 0.57 | 0.92 |
| oB (blur weight) | 84.2 / 73.5 = 78.8 | 79.6 | 0.43 | 0.73 |
| o5B | 77.0 / 73.8 = 75.4 | 77.0 | 0.50 | 1.17 |

(path error: rms position error against SLAM Dunk batch after a rigid fit, `rg2_path.py` = the set-4 agent's
`s4_path.py` with its own output folder.) Exposure per recording
(`rg2_expo.py`, `rg2_expo.out`): night 99.3-100 % of the images above 10 ms (12 ms: 97-100 %); day 0-6 %; 1_7 52 %.
`RGBTEMAX=10` on sequence_4_11 (300 frames): 299 of 300 images dropped, trajectory within 1 mm of the run without RGB
(the one image left at the start). Where every image is too long (sequence_4_10), the camera stays configured without
observations (v15; v14 stopped there with "camera 2 has no model", found by the turn test's night clips).

### 9.6 Time offset: factory 0 against -2.5 ms (user's instructions)

History [doc]: (1) ~20:55 the user asked for the offset and readout FIXED at the factory / documented values (offset 0
from the `.vrs`, readout 5.0 ms) with one pair of runs at -2.5 ms to measure the difference; set 1 then ran at 0
(RG2S1g0), and the pair below was started. (2) ~01:00: no more -2.5 ms runs (one running gTT second sample stopped and
deleted). (3) ~01:30: stop the offset-0 runs (set 1 RG2S1g0 was at its last two runs; let finish, nothing new started)
and CONTINUE with -2.5 ms, the value measured from the images on both pairs of glasses (the
`.vrs` factory field `TimeOffsetSec_Device_Camera` is 0 and has no readout); base the recommendation on -2.5 ms. So set
1 ran again at -2.5 ms (RG2S1g, 9.4) and the gTT second samples were completed. Readout 5.0 ms fixed throughout; no
time state open in any run after the 3000-frame test of 9.1 item 2.

The recommendation (`RGBUSE=3 RGBTRY=100 RGBTEMAX=10`, 10 Hz, v15) with the offset fixed at -2.5 ms (gTT) and at the
factory 0 (gT0), both samples (`rg2_tab_e5.md`) [meas]:

| recording | b | gTT (-2.5 ms) | gT0 (0 ms) | gT0 - gTT |
|---|---|---|---|---|
| sequence_2_11 | 89.6 / 94.8 = 92.2 | 93.6 / 94.9 = 94.2 | 94.8 / 94.9 = 94.8 | +0.6 |
| R_12_10cp | 77.4 / 72.5 = 75.0 | 87.7 / 87.5 = 87.6 | 88.5 / 81.3 = 84.9 | -2.7 |
| sequence_1_19 | 93.4 / 95.9 = 94.7 | 94.2 / 93.9 = 94.1 | 96.8 / 94.1 = 95.4 | +1.3 |
| sequence_4_11 (night: camera off) | 79.8 / 83.0 = 81.4 | 85.2 / 79.2 = 82.2 | 84.9 / 79.3 = 82.1 | -0.1 |
| sequence_3_17 | 83.2 / 79.5 = 81.3 | 85.6 / 84.0 = 84.8 | 80.1 / 78.4 = 79.2 | **-5.6** (both samples) |
| **mean** | 84.9 | **88.6** | 87.3 | -1.3 |
| mean without R_12_10cp | 87.4 | 88.8 | 87.9 | |
| ATE official (m) | 0.437 | 0.331 | 0.386 | |
| SLAM points followed into RGB per RGB frame | | 142 | 133 | -6 % |

(gTT is bit-identical to gT, the same use without `RGBTEMAX`, on sequence_2_11 and R_12_10cp in both samples: no image
there is exposed longer than 10 ms.) [read] The factory 0 loses 1.3 points on average, 5.6 on sequence_3_17 in both
samples, and passes 6 % fewer RGB observations through the gates (18 % over the first 1500 frames, section 6.1): it is
the worse model, as the image measurement (section 2.1: the centre row 2.55 ms after the stamp, both glasses) and
the filter's own estimate (-2.56 / -2.54 ms by day, -2.62 / -2.59 at night) say. The differences on the
other recordings are inside the rounding scatter. The literal instruction "factory values" was followed for the runs
it covered; the numbers do not support offset 0, and the final instruction (-2.5 ms) agrees with them.

### 9.7 Cost

The times of the full-length tables depend on the machine's load, which changed during the day (other agents' runs:
load 15-25 until 20:00, 4-10 after), so the cost is measured once more under one load (`rg2_time.sh`, `rg2_time.out`):
sequence_2_11, first 3000 frames, one thread, binary v15, the runs one after the other in the order b o g gT g5 o5 oB
gTT and then reversed; machine load 4-10 (16 cores) [meas]:

| arm | time per frame (ms), the two runs | mean | against b | solve / slide (ms) | points made on RGB per RGB frame |
|---|---|---|---|---|---|
| b | 74.5, 77.4 | 76.0 | | 54 / 21 | |
| o | 95.8, 102.9 | 99.4 | +31 % | 74 / 25 | 0 |
| o5 (5 Hz) | 87.6, 91.6 | 89.6 | +18 % | 66 / 24 | 0 |
| oB (blur weight) | 96.0, 97.2 | 96.6 | +27 % | 72 / 25 | 0 |
| g | 145.5, 148.4 | 147.0 | +93 % | 109 / 38 | 14.8 |
| g5 (5 Hz) | 128.2, 127.6 | 127.9 | +68 % | 93 / 35 | 28.1 |
| gT (`RGBTRY=100`; with and without `RGBTEMAX`: the same on this day recording) | 144.6, 136.1, 132.4, 133.1 | 136.5 | +80 % | 101 / 35 | 12.4 |

Full length, per frame, as the tables show them (mixed loads): b 98-101, o 115, o5 122, g 179, g5 163, gT 163, gB 195 ms.
[read] This segment's RGB share is higher than the full-length average (o +31 % here, +13 % over full lengths at a
constant load in section 3.5); the ranking is what counts: the rate halves o's extra cost (+31 -> +18 %) and takes a
quarter off g's (+93 -> +68 %); `RGBTRY=100` takes about an eighth off g's (+93 -> +80 %) - the creation tries are not
the cost, the points made and their observations in three cameras are; the blur weight costs nothing. The decoding
(7-9 ms per RGB image, from the logs) is done ahead in a prefetch thread only when the front end sees more than one
rayon thread (`PHPRE` default); whether it is inside these one-thread frame times I did not check [not verified].

### 9.8 Implementation and checks

| binary | adds | checks (`out/jobs/rg2_bit.out`: trajectory, observation log, log lines; 300 frames) |
|---|---|---|
| v11 | `RGBSTEP`, `RGBBLUR`, `RGBDIAG` | RGB off = `build/srif_u6` (R_01_easy with and without profile, sequence_2_11 candidate); RGB on = `rg_bin/v10` (sequence_2_11 g, R_12_10cp o, new switches given at their defaults); `RGBDIAG=1` changes one log line only; full length: `RG2oD` = `RGfo` on three recordings (trajectories identical); 39 unit tests pass |
| v12 | `src/vrs_rgb.rs`, `rsc::side_text` | = v11 (off, on); the side data from the `.vrs` = the files (sequence_2_11, R_12_10cp: trajectory and observation log identical) |
| v13 | `RGBBLURM`, `RGBBLURL` | = v12 (off, on); `RGBBLUR=1` = v11's |
| v14, v15 | `RGBTEMAX` (v15: every image too long) | = v13 (off, on) |

Every switch is one hook (README of core_rgb, "Second round"): `RGBSTEP` and `RGBTEMAX` in the loop of `rsc::setup` that
gives each frame its image; `RGBBLUR*` in `View::rgb_wt` (photo/track.rs), called where an RGB observation is made;
`RGBDIAG` in `Brk::rs_count` / `rs_done`. The `.vrs` reader (`vrs_rgb.rs`) has a small JSON parser, Python's `%g`
formatting, the rescaling of the RGB model from the sensor's 2880 px to the recorded 1408 px (scale 1/2, 16 px crop:
f' = f / 2, c' = (c + 1/2) / 2 - 1/2 - 16) and projectaria_tools' valid radii (1415 px at full size for RGB, 330 for
SLAM: not in the JSON) [read: they reproduce projectaria_tools' numbers on the recordings checked].

Not done: the directional blur covariance (9.3); `RGBW` scan (not needed: 9.1 item 2); full-length runs
of blur model 2, the second samples of gB on one recording (1_19) and of oP (dropped after the instructions of 9.6);
the patch against `srif/core` (superseded: core_gen absorbs the
design).
