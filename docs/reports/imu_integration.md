# Inertial integration of the filter: is it good enough, and what should change

2026-11-24. Estimator `srif/core` (reference binary `build/srif_u1`, reference runs `E2`); experiments in the copy
`srif/core_imu` (binary `srif/target/imu/release/srif_imu`). Scripts and outputs `out/jobs/im_*`, runs
`out/srif/*_IM*`, figures `report/imu/`. Every statement is marked **[measured]** (a number computed here, with the
script or file that holds it) or **[reading]** (interpretation, or a fact read in a document).

## 1. Verdict

**The integration is good enough; the gyroscope's calibration is not.** Nothing in how the filter integrates the
samples (scheme, form of the factor, its Jacobian, gravity, bias states) costs accuracy that can be measured. The one
thing wrong with the inertial factor is that the factory-rectified rate of imu-right is 0.1-0.3 % too high on the
first pair of glasses (too low on the other), by an amount that follows the temperature of the chip; the filter's
own inertial residuals show exactly this and nothing else (section 4). It accounts for a quarter to a half of the
heading error per turn. The half sample between our converter and VI-BA is a convention: the converter's reading
is the right one. The Earth's rotation, added on request, is not the steady heading rate and changes nothing
(section 8.1).

The heading study (`report/yaw_drift.md`, its sections 3.2 and 5.1) reached the scale-and-temperature conclusion
from the batch calibration and the camera's temperature while this was being written. What is added here: the
IMU's own temperature (recorded, and dropped by our converters), a model fitted on other recordings and tested held
out, the same scale read from the filter's own inertial residuals, the two-gyroscope check without any camera, and
the tests of the alternatives (scale as noise, time offsets, stamps, walks, Earth rate).

### What should change, in order

| # | change | expected gain: heading error per turn | expected gain: 5 s window error | how sure |
|---|---|---|---|---|
| 1 | **Correct the gyroscope scale of imu-right per pair of glasses** (three numbers per device from other recordings: device 1 about +1.3 +1.5 +1.6e-3 at 22 C), applied to the samples or as the start value and tight prior of the `gm` state | **-25 to -45 %**: k 0.74 -> 0.40-0.44 (4_11), 0.65 -> 0.29-0.44 (R_12); turn test, 12 clips: +0.40 -> +0.25 to +0.30 deg per turn, mean error 0.62 -> 0.47-0.54 deg [measured, one run each] | none (2.07 -> 2.12-2.15 %, 1.19 -> 1.17-1.19 %) [measured] | Direction: sure (all nine comparisons, and the filter's residuals carry the same scale). Size: one run per recording. Device 2 not tested (opposite sign, one recording with temperature). |
| 2 | **Keep the IMU temperature** (it is in the VRS, one sample in 1300; the converters drop it) and make scale and bias functions of it: scale x -0.14e-3 per K, bias y -0.30 mrad/s per K on device 1 | beyond a constant: **not shown** (turn test 0.537 with temperature against 0.474 with the constant; k equal within its error). Open loop the term is +-0.5e-3 within a recording (0.2 deg per turn) and 1.5e-3 between a cold and a warm recording (0.5 deg per turn) | none expected | The dependence: sure for the bias (correlation -1.00, three recordings), good for the scale (one line across six recordings; the two-gyro ratio moves the same way). The benefit in the filter: not demonstrated. Do it for the converter and the data; use it for the scale only after a test on a warm recording. |
| 3 | **Tighter bias walks** (VI-BA's 1e-5 rad/s/sqrt(s) and 1e-4 m/s2/sqrt(s) instead of 2.2e-5 and 8.6e-4; the batch's biases move at 0.5e-5 and 0.5e-4 once warm) | none (k +0.68 against +0.63 +- 0.17) | position none (0.553 against 0.553 / 0.544); rotation error over 5 s -5.5 % (0.1076 against 0.1139 deg) [measured, one sample] | Moderate: one sample; the rotation error is otherwise stable to 0.0005 between rounding variants. Warm-up needs the temperature bias (2) or the present walk for the first two minutes. |
| 4 | **Regularize the stamps of imu-right in the converter** (the sampling is regular; the 0.019 ms deviation of a single stamp is noise: alpha = 1.00 +- 0.01) | none expected | none shown (0.540 against 0.553 / 0.544, rotation error 0.1146 against 0.1139) [measured, one sample] | That the stamps are noisy: sure. Effect: 23-32 urad per frame interval along the rate (half the white noise), bounded. Costs nothing. |
| 5 | **Accelerometer-to-gyroscope offset of device 1: -0.4 ms on the factory value** (filter state -0.43 median of seven recordings, batch -0.17 to -0.53; device 2 needs +0.1); or `td`, `ta` as states | none (k unchanged with the states: +0.82 against +0.74, -0.58 against -0.51) | -0.03 on the short recordings with both states (0.520 against 0.553 / 0.544, one sample, at the edge of the spread); nothing on the long ones | Low. The offset itself is found by two estimators; its effect alone was not isolated. The `td` part is the images being late at short exposure, the exposure study's subject. |
| 6 | The Earth's vertical rate in the gyro model (`EARTHRATE`, section 8.1) | none: steady rate changes by -0.03 to -0.01 deg/min on four recordings (itself -0.13 to +0.11); turn test 0.196 against 0.194 and 0.505 against 0.506 [measured] | none (1.29 / 1.31, 1.16 / 1.17, 2.15 / 2.14, 0.82 / 0.81 %) | Sure that it does nothing now. Free and exact; have it before tightening the bias walks. Not the cause of the steady heading rate. |
| 7 | The second IMU | none that matters: the white noise of a turn would fall from 0.03 to 0.012 deg, the error is 0.25-0.4 deg and is scale | not measured | Data only. Gyro-left has half the noise of gyro-right, but the frame bends between them (1.5-3 times the sensor noise from 0.2 s) and its scale is no better known. Useful as a check, as here. |

![runs](imu/fig5_runs.png)

### What is fine as it is

- **The integration scheme** at 1 kHz: 1.3-2.6 urad rms per frame interval from a high-order reference, 2-5 % of the
  white noise, no systematic part (below 2 urad of heading per turn); VI-BA's closed-form hold is no closer. (At
  200 Hz, TUM-VI, it is a third to a half of the white noise: a higher-order step would matter there first.)
- **The reading of the time stamps**: the factory offsets are meant without Aria's documented half period (the two
  gyroscopes agree in time to 0.02 ms). VI-BA's hold on the factory value is half a sample late and it
  estimates that away. In the filter half a millisecond later changes nothing; half a millisecond earlier costs 0.03
  on the 5 s error.
- **The linear attitude rows of the factor's Jacobian**: exact rows give 0.550 against 0.553 / 0.544.
- **Gravity 9.806**: right to 1e-4; ten times that error changes nothing (0.540).
- **Per-frame bias states**: equivalent to per-window constants at these walks; only the walk densities differ (3).
- **The white noise densities**: gyro 5-30 % above the assumed value while worn, accelerometer equal; the filter's
  residuals are at the white level once the scale is taken out.
- **Do not model the scale error as noise** that grows with the rotation: the turn test gets worse (0.598 against
  0.506 deg). The long recordings agree (ATE 2.93 against 1.61 m on R_12).

- **Time offsets as they are, until the front end is understood**: every estimate says the images are late in
  daylight, and moving the samples (or the frame times, by exposure) that way makes the heading in turns worse
  (0.617 -> 0.646-0.660 deg on the eight daylight clips; section 8.3). Not an inertial fix.
- **Nothing at 200-300 deg/s in the integration or the sensor**: scheme 2-3 urad per interval, no saturation (446
  of 1000 deg/s), scale linear to 0.3e-3 against the second gyroscope (section 8.2).

What could not be determined is in section 7; the switches of the experiment copy in section 6; the three questions
added by the heading study (Earth rate, high rates, daylight timing) in section 8.

## 2. Question 1: the integration scheme

`im_q1.py`, table `out/jobs/im_q1_tab.md`, per-recording output `im_q1_<seq>.out`, figure `imu/fig1_schemes.png`.

On the real samples of ten Aria recordings (1 kHz) and two TUM-VI sequences (200 Hz), per 0.1 s frame interval,
with the batch's median biases removed:

- **A**: the estimator's scheme (`nav.rs` `predict`: midpoint of the linearly interpolated samples, one step per
  sample interval, the accelerometer rotated by the half step). My implementation follows the converter's cut of the
  samples at the frame times.
- **B**: VI-BA's scheme (`MotionIntegral.cpp` `integrate`, `PreIntegration.cpp` `enumIntegrationSteps`): the sample
  stamped t is held over the period before t, closed-form step for constant body rate and specific force.
  **Bs**: the same with the hold centred on the stamp (the interval moved by half a period).
- **C1**: reference for the point reading: cubic spline through the samples, RK4 with 400 steps per interval
  (800 steps change the result by less than 0.01 um/s). **C2**: reference for the average reading: the samples are
  means over the preceding period (spline through the running integral, its derivative integrated the same way).

![schemes](imu/fig1_schemes.png)

| recording | rate | A-C1 rotation rms / max [urad] | velocity rms [um/s] | position rms [um] | A-C1 mean rotation per interval, body x y z [urad] | A-C1 heading summed over the recording [urad] (per turn of absolute yaw) | B-C2 rotation rms / max | A-B rotation rms / max [urad] | A-B velocity [um/s] | A-B position [um] | A-B heading sum [urad] (per turn) | A-Bs rotation rms |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| R_01_easy | 1002 Hz | 1.6 / 4.7 | 8.8 | 0.75 | +0.009 +0.004 +0.006 | -16 (-1.75) | 1.7 / 6.3 | 327 / 1420 | 1256 | 78 | +279 (+31.17) | 1.2 |
| R_02_easy | 1002 Hz | 1.7 / 6.3 | 10.8 | 0.98 | +0.005 +0.004 -0.003 | -7 (-1.29) | 1.9 / 6.6 | 296 / 1585 | 1353 | 97 | +152 (+30.11) | 1.4 |
| R_03_easy | 1002 Hz | 1.7 / 6.1 | 9.5 | 0.78 | -0.015 -0.009 +0.009 | +26 (+1.80) | 1.9 / 7.4 | 329 / 940 | 1279 | 83 | -4 (-0.31) | 1.4 |
| R_04_medium | 1002 Hz | 2.4 / 10.1 | 12.7 | 1.08 | -0.004 +0.008 +0.006 | +13 (+0.71) | 2.5 / 11.8 | 426 / 2376 | 1604 | 111 | -268 (-14.49) | 1.7 |
| R_05_medium | 1002 Hz | 2.6 / 8.8 | 13.9 | 1.14 | +0.002 -0.005 +0.010 | -12 (-0.37) | 2.8 / 11.4 | 530 / 2208 | 1803 | 115 | +8 (+0.24) | 1.8 |
| R_06_medium | 1002 Hz | 2.5 / 9.9 | 12.1 | 1.03 | -0.011 +0.002 +0.002 | +35 (+0.89) | 2.7 / 10.6 | 521 / 2213 | 1970 | 124 | +27 (+0.70) | 1.8 |
| R_11_5cp | 1002 Hz | 1.3 / 6.8 | 12.7 | 0.97 | +0.007 -0.001 -0.003 | -24 (-0.46) | 1.4 / 7.0 | 352 / 2697 | 1717 | 96 | -128 (-2.41) | 1.1 |
| R_12_10cp | 1002 Hz | 1.3 / 6.7 | 12.1 | 0.92 | +0.003 +0.005 -0.000 | -9 (-0.08) | 1.4 / 9.9 | 337 / 2516 | 1723 | 96 | -43 (-0.39) | 1.1 |
| sequence_1_19 | 1003 Hz | 1.5 / 6.7 | 24.6 | 1.80 | -0.000 -0.001 +0.001 | +20 (+0.20) | 1.6 / 8.6 | 339 / 2874 | 2246 | 129 | -1111 (-11.12) | 1.2 |
| sequence_4_11 | 1002 Hz | 1.3 / 7.2 | 13.1 | 0.97 | +0.004 -0.008 +0.007 | -31 (-0.29) | 1.4 / 9.2 | 317 / 1752 | 1462 | 86 | -65 (-0.61) | 1.1 |
| room1 (TUM-VI) | 199 Hz | 18.7 / 83.4 | 68.8 | 5.49 | -0.100 -0.071 -0.027 | - | 20.2 / 102.8 | 1521 / 7188 | 4256 | 221 | - | 11.5 |
| outdoors1 (TUM-VI) | 199 Hz | 23.1 / 112.7 | 117.4 | 9.34 | +0.015 +0.014 -0.005 | - | 25.6 / 160.4 | 1354 / 8914 | 8059 | 420 | - | 16.9 |

White noise of the sensors over one 0.1 s interval at the densities the filter assumes: rotation 55 urad per axis,
velocity 248 um/s, position 14 um. The heading sums use the batch attitude to turn each interval's difference into
the world frame; "turn" is 2 pi of absolute yaw travelled (9 to 110 per recording, mostly head oscillation).

- **[measured]** At 1 kHz the estimator's scheme differs from the high-order reference by 1.3-2.6 urad rms per
  interval (2-5 % of the white noise), 9-25 um/s (4-10 %) and 0.8-1.8 um (5-13 %). VI-BA's closed-form step is the
  same distance from its own reference (1.4-2.8 urad), and the two schemes differ from each other by 1.1-1.8 urad once
  the hold is centred. The closed form buys nothing at this rate.
- **[measured]** Nothing systematic: the mean rotation difference per interval is below 0.015 urad on every body axis
  (1.5e-7 rad/s, against a gyro bias known to 1e-5 at best); the heading summed over a whole recording is at most 35
  urad (0.002 deg), at most 1.8 urad per turn; the slope on the signed yaw is 1.5-6 ppm. Coning and sculling are not
  visible at 1 kHz in this motion (rate up to 7 rad/s).
- **[reading]** Part of these differences is not scheme error at all: the spline also passes through the sample
  noise, and two interpolations of the same noisy samples differ. The numbers are upper bounds.
- **[reading]** What cannot be seen in the samples: rotation content above the sensor bandwidth (116 Hz for the
  gyroscope of imu-right) is filtered before sampling; coning from vibration above it would be a rate bias the
  samples do not show. Not determined.
- **[measured]** At 200 Hz (TUM-VI) the scheme error is 19-23 urad rms, up to 113 urad, 70-120 um/s: a third to a
  half of the white noise of one interval, with a mean of up to 0.1 urad per interval (1e-6 rad/s). Still below the
  noise, no longer negligible against it. A higher-order step would matter there before it matters on Aria.
- **[measured]** The half sample between the two readings of the stamps (A-B) is the large term: 300-530 urad,
  1.3-2.2 mm/s and 80-130 um rms per interval, five to ten times the white noise. It is a time shift, so it does not
  accumulate: summed over a recording the heading differs by 0.004-1.1 mrad (at most 31 urad, 0.002 deg, per turn).
  Which reading is right is question 2.

## 3. Question 2: the reading of the time stamps

### 3.1 What the documents say [reading]

- Aria's page on temporal alignment gives `a(t_Device) = a~(t_Device + dt_Device_Accel + 0.5 dt_sample)`, with
  `a~` the interpolated sample series, the same for the gyroscope, and the sentence "Note the appearance of 0.5 dt
  in previous equation, which stems from internal implementation choice." The camera stamps are the reference
  (offset 0) and mark the centre of the exposure. The IMU stamp is the data-ready signal timed on the MCU, "a time
  point after the instant for which the measurement is valid".
  (facebookresearch.github.io/projectaria_tools/docs/tech_insights/temporal_alignment_of_sensor_data and
  .../device_timestamping; the formula read on the page.)
- The recordings themselves name the chips: imu-right is a **BMI085**, imu-left a **BMI263** (`sensor_model` of the
  VRS stream configuration, `im_vrs_temp.py`) **[measured]**. The BMI085 gyroscope at 1 kHz output has a 116 Hz
  low-pass; its accelerometer is a separate chain.
- VI-BA holds the sample stamped t over the period before `t - dt` (centre `t - dt - period / 2`): Aria's formula.
  Our converter (`tools/lamaria_vrs.py`) takes the sample as the value at `t - dt_factory`: no half period.

### 3.2 The factory offset is in the point convention: the converter's reading is the device maker's [measured]

A measurement that uses neither our estimator nor our images:

1. **The two gyroscopes agree in time after their factory offsets** (`im_q3.py`): gyro-left rotated into the body
   frame against gyro-right, `w1 = (I + M) w0(t + d) + b`, gives d = +0.017, +0.047, -0.001, -0.003, -0.021, -0.006 ms
   (+-0.002 to 0.007) on R_01, R_04, R_12, 4_11, 2_11, 1_19. If the factory offsets needed Aria's half period, the two
   chips (1.00 and 1.25 ms) would be 0.125 ms apart.

**[reading]** The half sample between our converter and VI-BA is therefore VI-BA starting half a sample off (it
applies its hold to the factory value) and estimating it away: where its time offset is steady (R_02, R_03, R_04:
peak-to-peak below 0.09 ms) it ends at factory - 0.43 to - 0.49 ms, which is our reading to 0.01-0.07 ms.

### 3.3 Reference poses cannot decide it: each carries its own reading [measured]

Gyroscope integrated between consecutive reference attitudes over `[t0 + d, t1 + d]`, with the bias (knots every
60 s) and a 3x3 matrix fitted for every d (`im_q2d.py`, `im_q2b.py`; standard error from blocks of 40 intervals):

| recording | pseudo ground truth (0.2 s) | batch keyframes (0.6-0.8 s) |
|---|---|---|
| sequence_1_19 | +0.518 +- 0.026 | +0.258 +- 0.014 |
| sequence_1_20 | +0.476 +- 0.025 | +0.213 +- 0.015 |
| sequence_2_11 | +1.125 +- 0.065 | +0.907 +- 0.073 |
| sequence_4_11 | +0.224 +- 0.025 | +0.255 +- 0.013 |
| R_12_10cp | +1.061 +- 0.065 | +0.804 +- 0.046 |
| R_04_medium | - | +0.053 +- 0.014 |
| R_02_easy | - | +0.013 +- 0.004 |

(ms; positive: the gyro series must be read later than the converter puts it. Rms of the residual on
sequence_1_19 at d = -1, -0.5, 0, +0.5, +1 ms: pseudo ground truth 2241 1789 1449 1309 1430 urad, batch 1872 1168
536 521 1147; the curves are in `out/jobs/im_q2d_<seq>_<ref>.npz`.)

Each reference returns the reading of the system that made it: the batch its estimated offset (the values of 3.4
again), the pseudo ground truth 0.0-0.26 ms beyond the batch's. The minimum is sharp (0.004-0.07 ms) and says
nothing about which reading is true. The accelerometer through second differences of the reference positions
(`im_q2b.py`, sequence_1_19 only): against the batch keyframes +0.07 +- 0.03 ms (the batch's own
accelerometer-minus-gyro offset is 0.10 ms above factory there); against the pseudo ground truth -1.5 +- 0.2 ms
with 3 mm residuals, which I do not trust (its positions are 0.15-0.4 s apart).

### 3.4 What vision says, and the part that is not the IMU's [measured / reading]

Estimates of the gyro time shift `td` in the converter's reading (positive: the series must be read later), from
systems that have images in the loop (`im_runs.py`):

| recording | filter, `td` state (run IMc0: median after 60 s, 5th..95th percentile) | batch (VI-BA), median over its windows | filter `ta` (median) | batch `ta` |
|---|---|---|---|---|
| R_01_easy | +0.29 (+0.16 .. +0.44) | +0.39 | -0.42 | -0.43 |
| R_02_easy | +0.00 (-0.03 .. +0.03) | +0.01 | -0.31 | -0.45 |
| R_03_easy | +0.03 (-0.00 .. +0.06) | +0.06 | -0.41 | -0.36 |
| R_04_medium | +0.02 (-0.01 .. +0.04) | +0.05 | -0.21 | -0.53 |
| R_05_medium | +0.94 (+0.14 .. +1.56) | +0.90 | -0.72 | -0.17 |
| R_06_medium | +0.48 (+0.25 .. +1.50) | +0.71 | -0.51 | -0.30 |
| R_07_medium | +1.21 (+0.13 .. +1.70) | | -0.50 | |
| sequence_4_11 | +0.00 (-0.09 .. +0.10) | +0.19 | -0.43 | -0.49 |
| sequence_1_19 (device 2) | +0.12 (+0.05 .. +0.41) | +0.29 | +0.15 | +0.10 |
| sequence_1_20 (device 2) | | +0.25 | | |
| sequence_2_11 | (+1.68 at the end, earlier run Kagat) | +0.98 | | |
| R_11_5cp, R_12_10cp | (R_12: +1.61 at the end, Kagat) | +0.81, +0.79 | | |

(ms. `td`: on the converter's stamps; batch converted to the same reading, `dt - dt_factory + 0.5 period`.
`ta`: accelerometer minus gyroscope beyond the factory difference.)

- **[measured]** Where the offset is steady the filter's own state and the batch agree with the converter's
  reading to 0.00-0.06 ms (R_02, R_03, R_04, and the filter on 4_11). Two estimators with different front ends
  find the same value recording by recording (R_01 0.29 / 0.39, R_05 0.94 / 0.90, R_06 0.48 / 0.71).
- **[measured]** On the other recordings both find the images late against the gyroscope by up to 1.7 ms, moving
  within the recording. **[reading]** This is on the image side,
  not the IMU's: the exposure study (`out/jobs/ex_tdexpo.out`, another agent) finds the same shift growing as the
  exposure gets short (about +2 ms below 0.1 ms exposure).
- **[measured, not explained]** The exposure study's image-pair method gives +0.45 to +0.72 ms at exposures of 2-14 ms
  (R_02 +0.45, R_03 +0.72, 4_11 +0.48), where the filter's state and the batch give 0.00-0.19 on the same recordings.
  One of the two kinds of estimate is half a millisecond off at normal exposure; I did not find which. The coincidence
  with half a sample is noted.
- **[measured]** Accelerometer against gyroscope: on device 1 the filter's `ta` is -0.21 to -0.72 ms (median of seven
  recordings -0.43) and the batch's -0.17 to -0.53: the factory difference of -1.03 ms should be about -1.45. On
  device 2 both give +0.10 to +0.15 on a factory difference of -1.46 (so about -1.35). The two devices then have the
  same accelerometer-to-gyroscope delay, as two copies of one chip should; the factory value of device 1 is 0.4 ms
  off. The gyroscope's 116 Hz low-pass (a 3 ms average, section 4) against the accelerometer's wider one explains
  the sign and the size.

### 3.5 What half a millisecond does [measured]

- Open loop: section 2, A-B. Per 0.1 s factor 300-530 urad and 1.3-2.2 mm/s (five to ten sigma of the factor), no
  accumulation: at most 0.002 deg of heading per turn; position: velocity times shift, 0.7 mm at 1.4 m/s, constant.
- In the filter (`IMURAW` files with the stamps moved, `im_mkraw.py`; R_01..R_07, `im_tab.py`):

  | configuration | error per 5 s window, R_01 .. R_07 [%] | mean | rotation error [deg] | heading coefficient k, R_01..R_06 [1e-3] |
  |---|---|---|---|---|
  | reference (two samples; `E2` equals the first) | 0.37 0.66 0.35 0.49 0.56 0.63 0.81 / 0.36 0.64 0.35 0.50 0.56 0.66 0.74 | 0.553 / 0.544 | 0.1139 / 0.1137 | +0.63 +- 0.18 |
  | series read 0.5 ms later (td +0.5: VI-BA's hold on the factory value) | 0.39 0.65 0.38 0.47 0.58 0.57 0.72 | 0.537 | 0.1137 | +0.62 +- 0.17 |
  | series read 0.5 ms earlier (td -0.5), two samples | 0.36 0.64 0.36 0.54 0.59 0.69 0.86 / 0.35 0.66 0.36 0.52 0.59 0.79 0.83 | 0.577 / 0.586 | 0.1230 / 0.1216 | +0.66 +- 0.18 |
  | `td`, `ta` as states (`CAL=r0t0r1t1tdta`) | 0.37 0.55 0.38 0.48 0.62 0.65 0.59 | 0.520 | 0.1114 | +0.64 +- 0.17 |

  Half a millisecond later changes nothing (inside the reference's spread of 0.527-0.556 for one configuration).
  Half a millisecond earlier costs 0.03 on the 5 s error and 7 % on the rotation error, in both samples: the images
  are never early, they are on time or late (3.4), so the two directions are not symmetric. The heading coefficient
  does not move in any of them, as the open-loop figure says. With the offsets as states the short recordings gain
  0.03 (one sample, at the edge of the spread; most of it is R_07, whose `td` is 1.2 ms); on the long ones nothing:
  sequence_4_11 k +0.82 +- 0.12 against +0.74, 5 s error 2.16 against 2.07 %, ATE 2.64 against 2.33 m; sequence_1_19
  k -0.58 +- 0.11 against -0.51, 0.88 against 0.90 %. The turn test of the heading study goes the
  other way: with the samples read 1 ms *earlier* (its "+1 ms": the stamps moved later) it improves, 0.438 against
  0.509 deg, and with them read later, or with the `td` state, it gets worse (0.527 against 0.496, 0.533 against
  0.506). The 5 s errors and the heading in fast turns do not want the same shift: section 8.3.

### 3.6 The stamps of imu-right are a regular clock with stamp noise [measured]

`im_jit.py`. The sample period of imu-right is 0.9983 ms with a standard deviation of 0.030 ms from sample to sample
and a lag-1 correlation of -0.50 between consecutive periods; imu-left's is regular to 0.0001 ms. Using gyro-left as
the witness of the true rotation: `gyro0_k - M gyro1(s_k) = alpha (r_k - s_k) M d/dt gyro1`, with `s_k` the stamp and
`r_k` the stamp regularized over 101 samples, gives alpha = 0.97 +- 0.06, 1.01 +- 0.01, 0.98 +- 0.01, 1.04 +- 0.02
(R_12, 1_19, R_04, 4_11): the samples are taken on a regular clock and the 0.019 ms rms deviation of a single stamp
is noise. The converter and the estimator integrate with the noisy stamps: each cut at a frame time is displaced by
that much, 23-32 urad per frame interval along the rotation rate (white noise of the interval: 55 urad per axis),
opposite in consecutive intervals. Regularizing the stamps in the converter removes it. **[measured]** In the
filter (stamps regularized, `im_mkdj.py`, R_01..R_07, one sample): 0.540 % per 5 s window against 0.553 / 0.544,
rotation error 0.1146 against 0.1139 deg, k +0.64 against +0.63: no effect that one sample shows.

## 4. Question 3: the noise model

`im_q3.py` (`im_q3_<seq>.out`), `im_q3b.py` (`im_q3b.out`), `im_res.py`; figure `imu/fig3_noise.png`.

What the filter assumes (`run.sh`, tracks file `N` line, `io.rs`): accelerometer 7.845e-4 m/s2/sqrt(Hz) (x `NA`),
gyroscope 1.745e-4 rad/s/sqrt(Hz) (x `NG`), as continuous densities (variance of one sample = density^2 / dt); bias
walks `BAW` 8.6e-4 m/s2/sqrt(s), `BGW` 2.2e-5 rad/s/sqrt(s). VI-BA's defaults (`ImuNoiseModelParameters.h`):
sample variances 2.74e-5 (rad/s)^2 and 6.63e-3 (m/s2)^2, which at 1 kHz are densities of 1.66e-4 and 2.57e-3 (its
accelerometer is weighted 3.3 times less than ours); walks 1e-5 and 1e-4.

![noise](imu/fig3_noise.png)

- **[measured] There is no still moment in any recording** (six examined: no 3 s with the rate below 0.03 rad/s;
  the quietest 3 s have 0.04-0.42 rad/s rms). An Allan deviation of a sensor at rest cannot be made from this data.
- **[measured] White noise, from the spectrum while worn** (median over 4 s pieces, in the filter's convention
  sqrt(one-sided density / 2)): gyro-right has a plateau of 180-225 urad/s/sqrt(Hz) between 100 and 150 Hz (200-255 at 70-100 Hz) before
  its low-pass cuts (a notch at 330 Hz: an average over about 3 ms); gyro-left 100-110. The assumed 174.5 is the
  value of Aria's noise page (1e-2 deg/s/sqrt(Hz)); the worn plateau is 5-30 % above it and may contain vibration
  of the temple arm. Accelerometer of imu-right: 560-1170 um/s2/sqrt(Hz) between 150 and 250 Hz (below that the
  motion dominates), assumed 784.5. Both densities are right within about 25 %.
- **[measured] The difference of the two gyroscopes** (after the factory extrinsics, a fitted 3x3 matrix, a time
  shift and a constant): its Allan deviation at 5 ms is 190-330 urad/s/sqrt(Hz) as a white density, the two sensor
  noises added (sqrt(200^2 + 105^2) = 226). About the body x axis (nearest the vertical) it stays near that line
  up to 0.1 s on four of six recordings and is 1.5-2.5 times above it between 0.2 and 5 s; about y and z it is 2-3
  times above from 0.02 s on. The excess is not sensor noise: it is the frame bending between the temple arms and
  what a fixed matrix leaves of scale times rate. The floor is 150-180 urad/s at 10 s.
- **[measured] Bias walks, from the batch's bias per 5 s window** (twelve recordings): after the first 120 s the
  change between windows is 5.0 urad/s/sqrt(s) rms for the gyroscope (median 3.1; the filter assumes 22, VI-BA 10)
  and 46 um/s2/sqrt(s) for the accelerometer (median 25; filter 860, VI-BA 100). In the first 120 s: 16 and 168.
  The filter's walks are 4 times (gyro) and 19 times (accelerometer) what the batch's biases do when warm. The
  two-gyro difference read as a walk at 50-100 s gives 20-90 urad/s/sqrt(s) for the pair, an upper bound that
  includes bending and scale.
- **[measured] Warm-up.** The gyro bias of imu-right about y falls by 0.6-3.1 mrad/s over the first minutes on
  device 1 (R_01 1.0, R_03 1.8, R_04 1.6, R_11 1.9, R_12 1.5, 2_11 2.1, 4_11 3.1; R_05 none), 0.6 on device 2;
  about x and z 0.0-0.6. An exponential fits with a time constant of 40-140 s. It is the temperature: see 5.5.
  The filter follows it: its y bias is within 0.1-0.5 mrad/s of the batch's at 30, 60 and 120 s on the long
  recordings (`im_q3b.out`), at the price of a walk that is 4 times too loose afterwards.
- **[measured] Residuals of the inertial factors in the filter** (`IMURESLOG`, runs IMr0 on R_01 and R_04,
  `im_res.out`; the residual of each 0.1 s factor when it becomes rows, against what the assumed noise gives over
  the factor):

  | part | R_01: residual rms per axis | ratio to the assumed noise | R_04: residual rms | ratio | beyond 3 sigma (R_01 / R_04) |
  |---|---|---|---|---|---|
  | attitude | 80 urad | **1.45** (first 120 s 1.50, later 1.19) | 97 urad | **1.75** (2.20, 1.25) | 4.5 % / 8.6 % |
  | velocity | 122 um/s | 0.49 | 112 um/s | 0.45 | 0 |
  | position | 6.0 um | 0.42 | 5.5 um | 0.38 | 0 |
  | accelerometer bias | 56 um/s2 | 0.21 | 51 um/s2 | 0.19 | 0 |
  | gyro bias | 0.55 urad/s | 0.08 | 0.76 urad/s | 0.11 | 0 |

  A residual left after the estimate has used the factor should be below 1. Velocity, position and the biases are
  (the bias states move 5 to 13 times less per frame than their walks allow, as the batch's biases say they should).
  **The attitude part is not: the images contradict the gyroscope increments by 1.5-1.75 times the gyroscope's white
  noise, with 4-9 % of the components beyond 3 sigma.** **[reading]** The white density is right (above), so this is
  an error that is not white noise: the scale and axis errors of the gyroscope times the rotation made (2e-3 of the
  0.12 rad a frame turns at the rms rate is 240 urad), the stamp noise (23-32 urad, 3.6), the image time (3.4), and
  the image measurements themselves. The factor's covariance has no term that grows with the rotation.
- **[measured] The excess is the gyroscope scale, and nothing else** (`im_res2.py`, `im_res2.out`). By rotation made
  over the factor the attitude residual is 0.92 / 0.76 of the white noise below 0.02 rad (R_01 / R_04), 1.06 / 1.02
  at 0.02-0.05, 1.33 / 1.66 at 0.05-0.1, 2.27 / 2.97 at 0.1-0.2 and 3.10 / 4.04 above 0.2 rad. A least-squares fit
  `residual = S rotation + tau (change of the rate)` over all factors gives a diagonal S of -1.22 -1.74 -0.43e-3
  (+-0.06 to 0.08) on R_01 and -2.10 -1.68 -1.03e-3 (+-0.07 to 0.14) on R_04, off-diagonal entries below 0.2e-3, tau
  = +0.067 +- 0.007 and +0.001 +- 0.001 ms; without that part the residual is 54 and 51 urad, 0.98 and 0.92 of the
  white noise. The estimate turns less than the gyroscope says, by half to all of what the batch gives for the
  scale error of these recordings (+2.4 +2.5 +1.1 and +2.0 +2.9 +1.7e-3). So: the white densities are consistent with
  the filter's own residuals, there is no time shift left in them on these two recordings, and the one thing the
  inertial factor gets wrong is a rate that is 0.1-0.25 % too high on every axis.

## 5. Question 4: what the filter loses by its approximations

### 5.1 (a) The attitude rows of the factor's Jacobian

The filter takes `d log(Rp^T Rb)` as the identity on both frames; the exact rows are `Jr^-1(th)` and `-Jl^-1(th) Phi`
with th the attitude residual at the point of linearization (relative error |th| / 2). Switch `IMUJR=1` of the copy
(section 6). **[measured]** R_01..R_07, error per 5 s window: 0.5500 % with the exact rows against 0.5529 and 0.5443
for the two samples of the reference (per recording 0.36 0.63 0.35 0.50 0.57 0.63 0.81 against 0.37 0.66 0.35 0.49
0.56 0.63 0.81); rotation error 0.1144 against 0.1139 / 0.1137 deg; heading coefficient +0.63 +- 0.17 against +0.63.
No effect. One sample; the difference from the reference is inside the difference between the reference's own two
samples, so a second one was not made. Fine as it is.

### 5.2 (b) No gravity-direction state

**[reading]** In VI-BA the world gravity is a direction variable that is constant in a single session
(`SingleSessionProblem.h`: "constant unless computing marginal factors"); the batch runs here fix it at (0, 0,
-9.81). A gravity direction in a single session is the same degree of freedom as the tilt of the world frame, which
the filter carries in its poses and in the prior.


### 5.3 (c) Gravity magnitude

**[reading]** Normal gravity at 47.38 N is 9.8084 m/s2 at sea level, 9.807 at 450 m: the filter's 9.806 is right to
about 1e-3 m/s2 (1e-4), the batch's 9.81 is 3-4e-3 high. A wrong magnitude is an accelerometer scale error of
the same relative size along gravity; the accelerometer scales of the factory calibration are uncertain by 1-3e-3
(batch against factory), ten times more.
**[measured]** `GRAVITY=9.816` (1e-3 above the filter's value, ten times the likely error) on R_01..R_07: 0.5400 %
per 5 s window against 0.5529 / 0.5443, rotation error 0.1140 against 0.1139 / 0.1137 deg. No effect; one sample, inside
the reference's own spread. Fine as it is. (The fits of 3.3 put a free gravity magnitude 0.007-0.008 m/s2 below
9.81 together with a free accelerometer matrix; that is 9.802-9.803 and not better determined than a few 1e-3.)

### 5.4 (d) Biases as per-frame random-walk states against per-window constants

**[reading]** With the filter's walks a bias may change per 0.1 s frame by 7e-6 rad/s and 2.7e-4 m/s2 (one sigma).
The white noise of the same frame, as a rate, is 5.5e-4 rad/s and 2.5e-3 m/s2: the freedom a per-frame state has
inside a 5 s window is 80 times (gyro) and 9 times (accelerometer) below what one frame can see, so within a window
the state behaves as a constant; what differs from the batch is the walk density between windows (section 4).
**[measured]** VI-BA's walks in the filter (`BGW=1e-5 BAW=1e-4`, 2 and 9 times tighter; R_01..R_07, one sample):
error per 5 s window 0.42 0.66 0.38 0.45 0.57 0.64 0.75, mean 0.553 (reference 0.553 / 0.544); rotation error 0.1076
deg against 0.1139 / 0.1137 (-5.5 %, where every other variant of this study stays within 0.0005 of the reference
unless it changes the gyro timing); heading coefficient +0.68 +- 0.17 against +0.63. The tighter walks are what the
data support (section 4) and they improve the rotation over 5 s a little; they do not change the position error or
the heading in turns.
**Not finished:** the accelerometer noise at VI-BA's level (`NA=3.3`) ran on three recordings only (0.39 0.67 0.43 on
R_01..R_03 against 0.37 0.66 0.35) before the queue was given to the questions of section 8; no conclusion.

### 5.5 Temperature: the gyroscope's bias and scale follow it, and the samples carry it [measured]

`im_vrs_temp.py`, `im_q4e.py` (`im_q4e_<seq>.out`), `im_mktemp.py` (`im_mktemp_model.out`); figure
`imu/fig4_temperature.png`.

![temperature](imu/fig4_temperature.png)

- One IMU sample in about 1300 carries a temperature (every 1.3 s, both IMUs; `MotionData.temperature`, NaN in the
  others). The converters drop it, and the header of the batch tables says the samples carry none. imu-right starts at
  10-13 C in the winter recordings (20 C in sequence_2_11) and warms by 5-13 K, most of it in the first five minutes.
- **Bias.** The batch's gyro bias y of imu-right is a straight line in the IMU's temperature: -0.30, -0.32, -0.27
  mrad/s per K on 4_11, R_12, 2_11, correlation -0.99 to -1.00, 0.02-0.04 mrad/s rms about the line (x: -0.03 to
  -0.06, z: -0.01 to -0.05 per K). Device 2 (1_19): x +0.07, y -0.09 per K. The BMI085 data sheet allows +-0.26 mrad/s
  per K.
- **Scale.** The batch's gyro scale of imu-right against the factory matrix falls with temperature, about x by
  -0.15, -0.20, -0.11e-3 per K within 4_11, R_12, 2_11 (correlation -0.90 to -0.95), and the recordings line up on one
  line across their different temperatures: over six recordings of device 1 (R_01, R_04, R_06, R_12, 2_11, 4_11)
  `e_x(T) = +1.70e-3 - 0.142e-3 (T - 20 C)`, `e_y = +1.95e-3 - 0.155e-3 (T - 20)`, `e_z = +1.68e-3 - 0.043e-3 (T - 20)`
  (e: the factory-rectified rate is 1 + e times the true one), 0.33-0.43e-3 rms about the model. The x error is zero
  at 32 C and +2.7 to +3.2e-3 at the 10-13 C at which these recordings start: the over-rotation of
  `report/drift_analysis.md` (1e-3 is 0.36 deg per turn). R_03, whose batch scale was the unexplained exception in
  `report/E_oracle_data.md` (0.01 %), is the recording with the warmest camera (24-39 C). Device 2 has the opposite
  slope (+0.17 to +0.24e-3 per K on 1_19, one recording). The data sheet allows +-0.3e-3 per K.
- **Held-out prediction.** Fitting the model on five recordings and predicting the batch's x scale of the sixth: rms
  error 0.27-0.80e-3 (median 0.39) with the temperature model, 0.29-1.76 (median 0.95) with one constant, 0.32-2.92
  (median 1.8) with the factory matrix.
- **Without camera or estimator**: the scale of gyro-left against gyro-right about body x changes by 0.8-1.4e-3 in
  the first minutes of every recording (correlation with the temperature of imu-right +0.90 to +0.96, slope +0.17 to
  +0.25e-3 per K: the sign of imu-right's scale falling), and their matrix differs between recordings by up to
  1e-2 on the diagonal. This confirms that a gyro scale moves by 1e-3 during warm-up; it does not say which chip.
- **[reading]** Within a recording temperature and time since the start rise together, so the slopes inside one
  recording could also be the batch settling. The agreement across recordings that start at 12 and at 25 C, and the
  two-gyro ratio, speak for temperature. The scale truth is the batch's, which estimates it together with the camera
  intrinsics (the focal length trades with it, `out/jobs/cs_status.txt`).

**In the filter [measured].** The samples of the recording under test were divided by `1 + e` on each axis before the run
(`IMURAW` files of `im_mktemp.py`; the model always fitted on the *other* recordings of the device):
`gsC` one constant (the model at the mean temperature of the other recordings: e = +1.3 +1.5 +1.6e-3),
`gsT` the temperature model, `gsB` the batch's own median scale of the recording under test (an oracle; only the diagonal,
not the batch's full matrix that `drift_analysis.md` and the turn test's "oracle gyro matrix" use).

Full recordings (k: heading error increment per rotation made over 20 s windows against the pseudo ground truth,
1e-3 rad/rad = 0.36 deg per turn, `im_tab.py`; one run each):

| | 4_11: k [1e-3] | heading at the end [deg] | ATE [m] | 5 s error [%] | R_12: k [1e-3] | heading at the end | ATE | 5 s error |
|---|---|---|---|---|---|---|---|---|
| reference | +0.74 +- 0.12 | +3.42 | 2.33 | 2.07 | +0.65 +- 0.12 | -2.49 | 1.61 | 1.19 |
| gsC, constant from other recordings | +0.40 +- 0.12 | +2.73 | 1.79 | 2.15 | +0.44 +- 0.13 | -2.46 | 1.48 | 1.19 |
| gsT, temperature model from other recordings | +0.44 +- 0.12 | +3.81 | 2.12 | 2.13 | +0.29 +- 0.13 | -2.19 | 1.35 | 1.17 |
| gsB, the recording's own batch scale | +0.39 +- 0.11 | +2.04 | 1.47 | 2.12 | +0.43 +- 0.13 | -2.79 | 1.65 | 1.17 |

Turn test (`tools/turntest.sh` of the heading study, run through `out/jobs/im_turn.sh`; the copy with the switches
off reproduces its reference table: 0.506 deg, A +0.458, B -0.213). On the 12 clips of sequence_4_11, R_12_10cp and
sequence_2_11 (device 1; tables `out/jobs/yw_tt_IM*.txt`, `im_tt_*.out`):

| | mean abs. heading-change error [deg] | error per full signed turn [deg] |
|---|---|---|
| reference | 0.618 | +0.399 +- 0.116 |
| gsC | 0.474 | +0.245 +- 0.103 |
| gsT | 0.537 | +0.298 +- 0.117 |
| gsB | 0.519 | +0.284 +- 0.115 |

- A gyro scale taken from other recordings of the same glasses removes 25-45 % of the heading error per turn in
  both tests (k 0.74 -> 0.40-0.44 and 0.65 -> 0.29-0.44; turn test +0.40 -> +0.25 to +0.30 deg per turn, mean error
  0.62 -> 0.47-0.54 deg). It does as well as the recording's own batch scale. The error per 5 s window does not move.
- **The temperature dependence does not show in the filter**: the model with temperature is not better than the
  constant (turn test 0.537 against 0.474; k equal on 4_11, lower on R_12, each within one standard error). The
  dependence is real in the data and worth 0.5e-3 around the constant within these recordings, 0.2 deg per turn open
  loop; the tests here do not resolve it. Where it must matter is across recordings: a constant fitted on cold
  recordings is 1.5e-3 off on a warm one (2_11, R_03).
- The heading at the end of a recording moves by a degree between these variants without order: it is not a measure
  one run can use.
- **The scale as noise instead** (switch `GSCALESIG=2e-3`: the attitude block of the factor's covariance gets
  `sigma^2 |rotation made|^2`): turn test 0.598 deg (4e-3: 0.594) against 0.506, device 1 per turn +0.55 against +0.46.
  Worse: in a turn the images are the weaker side, and giving them the weight makes the heading worse. The scale has
  to be corrected, not allowed for. On the full recordings the same: 4_11 k +0.57 +- 0.16,
  heading at the end +4.20 deg, ATE 2.45 m (reference +0.74, +3.42, 2.33); R_12 k +0.67 +- 0.19, -5.69 deg, 2.93 m
  (reference +0.65, -2.49, 1.61). On R_01..R_07: 0.560 % per 5 s window (reference 0.553 / 0.544), rotation error
  0.1099 against 0.1139 deg, k against the batch +0.47 +- 0.14 against +0.63 +- 0.18: the short recordings alone would
  have suggested a gain.
- About 0.3-0.4e-3 of k (0.10-0.15 deg per turn) stays with any gyro scale: not the inertial part's (the turn test's
  own table has the camera intrinsics as the other half).

### 5.6 (e) The second IMU

`im_q3.py`. **[measured]** Gyro-left (BMI263) has half the white noise of gyro-right (BMI085): 100-110 against
180-225 urad/s/sqrt(Hz). An optimal average of the two has 94 (0.43 of gyro-right alone); a plain mean 113-120.
The difference of the two is white only at short times (section 4): from 0.2 s the bending of the frame is 1.5-3
times the sensor noise, so a rigid average gains less than the white figure unless the relative rotation is a
state (VI-BA's two-IMU mode has it). Relative scale: the diagonal of the fitted matrix is -1.5 -3.0 +2.5 (R_01),
-1.7 -5.0 +3.9 (R_04), -0.9 -0.2 -0.3 (R_12), -1.5 +3.8 +0.8 (4_11), +0.6 +6.0 +0.3 (2_11), +1.1 -1.0 +2.8e-3
(1_19, the other device): the two factory-calibrated gyroscopes disagree by 1-6e-3 in scale, differently in every
recording. Relative time shift: 0.00 +- 0.03 ms.
**[reading]** Heading per turn: the white noise of gyro-right over a 5 s turn is 0.48 mrad (0.03 deg); the optimal
average would make it 0.21 mrad. The heading error in turns is 0.25-0.4 deg per turn and follows the rotation made:
it is scale, not noise, and the second gyroscope's scale is no better known (its batch-free ratio to the first moves
by 1e-3 with temperature too). Fusing halves a term that is a tenth of the problem. What the second gyroscope
is good for is a model-free check of the first one's scale and timing, as used here.

## 6. Experiment switches in `srif/core_imu` (all off by default)

Copy made with `cp -r srif/core srif/core_imu`, package renamed `srif-imu`, binary `srif_imu`, `"core_imu"` added
to the `members` line of `srif/Cargo.toml` (next to another agent's `core_expo`). Build:
`TARGET=imu JOBS=2 srif/build.sh build --release -p srif-imu`.

With the switches off the copy reproduces `build/srif_u1` on 300 frames of R_01_easy **[measured]**
(`out/jobs/im_bit.sh`, `im_bit.out`): observation log identical (231838 lines), log lines without times identical,
trajectory identical in every column but the last, which is the wall time of the frame (the two trajectories without
that column have the same md5, c44ddf81...). On the full recordings R_01..R_07 the copy with defaults gives the
reference runs `E2` (0.5529 % mean; R_05 compared to the bit: identical). The copy was rebuilt twice when `GSCALESIG`
and `EARTHRATE` were added, and the check repeated each time with the same result (`im_bit2.out`, `im_bit3.out`).

| switch | file, function | what it does |
|---|---|---|
| (holder) | `src/nav.rs`: `ImuSw`, `imu_sw()` | reads the switches once; prints one line when any is on |
| `IMUJR=1` | `src/points.rs`, `Win::imu_lin`; helper `jr_inv` in `src/nav.rs` | attitude rows of the inertial factor's Jacobian with the exact derivative of the logarithm: block on the newer frame `Linv diag(I, Jr^-1(th), I, I, I)`, block on the older frame `-Linv diag(I, Jr^-1(-th), I, I, I) Phi`, th the attitude part of `boxminus(xb, predict(xa))` at the point where the Jacobian is taken. Not in `imu_lin_c` (the path with IMU calibration states). |
| `BGWARM=A`, `BAWARM=A`, `WARMT=tau` (120) | `src/nav.rs` `inertial_at`; used in `src/optimize.rs` (covariance of the newest factor, where the frame is created) and `src/points.rs` `Win::linv_of` (merged factor; it gets the time of the newer frame as a new argument, passed in `src/slide.rs`) | bias walks of the factor covariance multiplied by `1 + A exp(-t / tau)`, t since the first frame. Implemented, identical when off; **not run** (section 7). |
| `GSCALESIG=s` (`GMISSIG=m`, default s) | `src/nav.rs` `add_scale_cov`; called in `src/optimize.rs` and `src/points.rs` `Win::linv_of` right after the factor covariance is made | attitude block of the factor covariance gets `diag(s^2 th_a^2 + m^2 (th^2 - th_a^2))`, th the rotation made over the factor: an unknown gyro scale and axis error as noise. Makes the heading worse (5.5): not to be ported. |
| `EARTHRATE=<latitude, deg>` (`EARTHNORTH=<deg>` adds the horizontal component, north at that angle from world x towards y) | field `Inertial::earth` in `src/nav.rs`, set in `src/io.rs` next to `BAW`, `BGW`; used in `predict` and `transition` (`src/nav.rs`) | the rate used is `w_meas - bg - R^T w_earth`, `w_earth` the Earth's rate in the world frame (z up), with R of the start of each sample step. Its dependence on the attitude is left out of the Jacobians (5e-5 rad/s times the step); Coriolis and centrifugal terms are not added (2 Om v = 2e-4 m/s2 at walking speed). Not in `transition_cal` (the path with IMU calibration states) nor in the lifted links. Section 8. |
| `IMURESLOG=<file>` | `src/slide.rs`, `Brk::ingest_imu` | one line per inertial factor when it becomes rows: time of the newer frame, length, `boxminus(x_newer, predict(x_older))` (15) and the whitened residual (15). Diagnostic, no effect on the estimate. |

Everything else was done without code, through switches the reference binary has: other readings of the sample
times, other gyro scales and regularized stamps through `IMURAW=<csv>` (files made by `im_mkraw.py`, `im_mktemp.py`,
`im_mkdj.py` in `out/jobs/im_raw/`), `GRAVITY`, `BGW`, `BAW`, `NA`, `NG`, `CAL=r0t0r1t1tdta`. With `IMURAW` set to the
unchanged `imu0/data.csv` the result differs from the tracks file's segments at rounding level (0.15 mm after 30 s
on R_01_easy), so an `IMURAW` run is also a rounding sample of the reference.

## 7. What I could not determine

- **Whether the gyroscope is read right to better than about 0.5 ms against our images at normal exposure.** The
  factory value's convention is settled (3.2), and the filter's state and the batch agree with it to 0.00-0.06 ms
  on the recordings where the offset is steady. But the exposure study's image-pair estimate is +0.45 to +0.72 ms on
  some of the same recordings, and I did not find which is biased.
- **The accelerometer-to-gyroscope offset independently of an estimator.** The -1.35 to -1.45 ms is the filter's
  state and the batch's; I did not make a model-free measurement (the two accelerometers with the lever arm would
  give one). Its effect in the filter was not isolated either: files with the accelerometer moved (`tam04`, `tap10`
  of `im_mkraw.py`) exist and were not run; the runs with `td` and `ta` as states move both.
- **Sensor noise at rest.** No recording has a still moment; the densities are from spectra while worn and may contain
  vibration of the frame (gyro-right: 5-30 % above the assumed value). Bias instability of a single sensor could not
  be separated from the bending of the frame and from scale times rate.
- **Rotation above the sensor bandwidth** (coning from vibration beyond 116 Hz): not visible in the samples.
- **The scale truth.** The gyro scale and its temperature slope are the batch's estimates (which trade with the
  camera intrinsics), supported by the filter's own inertial residuals (section 4) and, for the slope, by the ratio
  of the two gyroscopes, which cannot say which chip moves. The slope of device 2 rests on one recording. Whether the
  factory matrix is simply valid at 32 C (a warm device on the calibration station) is my reading of the fit's zero
  crossing, not a documented fact.
- **The temperature model against a constant in the filter.** Within the runs made the temperature-dependent scale
  is not better than a constant scale (5.5); the difference between them (0.5e-3 around the constant) is below what
  one run per recording resolves (standard error of k 0.12e-3 with heading end values that move by a degree
  between variants).
- **Warm-up walk.** The switch `BGWARM` exists and was not run: the filter follows the warm-up bias with its present
  walk, and the bias is a function of the recorded temperature, which is the better model.
- **Why the heading in fast turns improves when the samples are read earlier while every estimate of the offset,
  and the 5 s errors, say later** (8.3). My hypothesis that the lateness of the images by exposure explains the
  0.3-0.5 deg steps was tested and not confirmed. What the steady heading rate of the daylight recordings is: only
  that it is not the Earth's rotation (8.1).
- **The Earth rate in the data**: neither the batch's biases nor the filter's are quiet enough to show 5e-5 rad/s
  (8.1). The horizontal component was not run (the switch takes a north angle; none was given).
- **Second samples.** Most estimator results here are one run per configuration and recording set (the reference:
  two, plus `E2`); effects are claimed only where stated. The long recordings with a `td` state, the gravity run,
  the exact Jacobian and the walks have one sample each.
- **Reference-pose fits on more recordings for the accelerometer** (`im_q2b.py`): made on sequence_1_19 only; the
  gyroscope part on seven (`im_q2d.py`).
- **TUM-VI in the estimator**: the 200 Hz scheme error (19-23 urad per 0.1 s) was measured on the samples only.

## 8. Questions added by the heading study (`report/yaw_drift.md`)

### 8.1 The Earth's rotation

The filter takes the world as inertial. The gyroscope measures the rate against inertial space: `w_meas = w + R^T
w_E + bg`, with `w_E` = 7.292e-5 rad/s about the Earth's axis; at 47.4 N the vertical component is 5.37e-5 rad/s =
0.185 deg/min, the horizontal one (towards north) 4.94e-5 rad/s = 0.170 deg/min.

**What it can do, from the attitudes of the recordings [measured, `im_earth.py`, `im_earth_<seq>.out`].** The head is
not level: the direction of "up" in the body is 26-31 deg (median) from its mean direction, 54-66 deg at the 90th
percentile (2_11, R_12, 4_11, 1_19), so `R^T w_E` is not a constant in the body and a bias cannot hold all of it.
If the bias state followed the apparent bias with a time constant tau and the heading followed the gyroscope, the
heading would turn at (deg/min; vertical component; with the horizontal one the figures move by +-0.02 depending
on where north is):

| | tau 10 s | 60 s | 300 s | a constant bias | nothing absorbed |
|---|---|---|---|---|---|
| sequence_2_11 | +0.044 | +0.062 | +0.061 | +0.066 | +0.185 |
| R_12_10cp | +0.031 | +0.053 | | +0.058 | +0.185 |
| sequence_4_11 | +0.048 | +0.075 | | +0.079 | +0.185 |
| sequence_1_19 | +0.039 | | | +0.058 | +0.185 |

Always positive (the estimate would turn with the stars, counter-clockwise), at most 0.19 deg/min, 0.03-0.08 with a
bias that follows. **[reading]** It is not ours: the daylight recordings of glasses A turn the
other way (-0.13 and -0.09 deg/min with the focal states, table below).

**What the bias states do when the head attitude changes [measured].** The batch's gyro bias per 5 s window was
fitted as `c + d T + d2 T^2 + G u` with u the mean direction of up in the body over the window; the Earth's vertical
rate predicts G = +5.4e-5 rad/s times the identity. The entries of G come out between -12 and +11e-5 with standard
errors of 2-6e-5, a few at three to four standard errors (R_12: +7.4 +- 2.0, +8.5 +- 2.4, -9.2 +- 3.5; 4_11: +10.9
+- 3.1, -11.9 +- 2.9), none repeated from one recording to the next, and the term lowers the residual from 4.2 to
4.2, 2.9 to 2.7 and 3.9 to 3.7e-5 rad/s. The batch's biases are too noisy (3-6e-5 per window) to show the Earth
rate, and they bound an attitude-dependent bias of imu-right (Earth rate and g-sensitivity together) at about
1e-4 rad/s per unit of u, 0.1 mrad/s per g. The filter's own bias about the axis nearest the vertical moves by
0.2-0.5 mrad/s over minutes (section 4), ten times the Earth rate: it cannot show it either.

**In the filter [measured].** Switch `EARTHRATE=47.4` of the copy (section 6; vertical component only), with the
focal states on (`CAL=r0t0r1t1i0i1 CALINT=f`; the copy with the switch off reproduces the heading study's `Kf` runs
to the digit on sequence_2_11, so `Kf` is the baseline on the other recordings). Steady rate b and turn term k of
`error = b x time + k x turn` over 30 s windows (`im_rate.py`, the fit of the study's `yw_winrate.py`; `im_rate.out`):

| recording | focal states: rate b [deg/min], k [deg/turn] | with the Earth's vertical rate: b, k | change of b | 5 s error [%], ATE [m]: without / with |
|---|---|---|---|---|
| sequence_2_11 (A, day) | -0.133 +- 0.083, +0.12 | -0.138 +- 0.084, +0.11 | -0.005 | 1.29 / 1.31, 1.76 / 1.73 |
| R_12_10cp (A, day) | -0.093 +- 0.054, +0.35 | -0.108 +- 0.054, +0.36 | -0.015 | 1.16 / 1.17, 1.17 / 1.29 |
| sequence_4_11 (A, night) | +0.109 +- 0.082, +0.30 | +0.078 +- 0.080, +0.29 | -0.031 | 2.15 / 2.14, 2.61 / 2.33 |
| sequence_1_19 (B) | -0.026 +- 0.034, -0.03 | -0.034 +- 0.032, -0.03 | -0.008 | 0.82 / 0.81, 0.25 / 0.27 |

(Reference of the fit: the batch trajectory. The halves of each recording
keep their rates too, e.g. 2_11 +0.08 / -0.38 without and +0.06 / -0.37 with.)

Turn test with the batch calibration applied to the inputs (`TRKS=ik PHCALB=1`, 24 clips): 0.196 deg with the Earth
rate against 0.194 without, per turn A +0.143 against +0.141, B -0.018 against -0.016. On the plain tracks (28 clips): 0.505 against 0.506,
per turn A +0.460 against +0.458, B -0.214 against -0.213.

- **The Earth rate is not the steady rate, and modelling it changes nothing that can be measured.** The rate moves
  by -0.03 to -0.01 deg/min, in the predicted direction (less positive), five to forty times less than the Earth
  rate itself and several times less than the lag model above. **[reading]** A slow gyroscope error does not pass
  into the heading in this filter the way a scale error does in a fast turn: at 5e-5 rad/s the images hold the
  heading over the window and the difference goes to the bias state, whose walk (2.2e-5 rad/s/sqrt(s)) lets it move
  by the whole Earth rate in six seconds. By the same argument the steady daylight rate cannot be a gyro
  rate error of that size either; it would have to be 1e-4 rad/s or more and not absorbed, or come from the images.
- With the walk the data support (section 4; `BGW=5e-6` here) the bias follows four times more slowly and the
  Earth rate could matter more. **[measured]** With that walk
  and the focal states: sequence_4_11 b = +0.104 +- 0.073 without and +0.077 +- 0.075 with the Earth rate. A change
  of -0.03 deg/min again: still nothing, and the tighter walk itself does not move the rate either (+0.11 -> +0.10).
- **The horizontal component.** Its direct contribution to the heading rate is zero (it is horizontal); it acts
  only through a bias that absorbed it at another head attitude or heading, +-0.02 deg/min in the lag model. Leave
  it out. Two slowly varying states for it are not defensible with this sensor: they are a gyrocompass, and what
  they would have to be told apart from is a bias that moves by 0.3 mrad/s per K (six Earth rates per kelvin) and
  a scale error of 1e-3 times the rate. If the horizontal component is ever wanted, north should come from outside
  (the recordings have a magnetometer and GPS streams), as a fixed angle (`EARTHNORTH` of the copy takes one).
- **Defensible as a change**: adding the vertical component is free, exact, and harmless (no state, one latitude);
  it is worth having before the bias walks are tightened. It is not a fix for anything measured here.

### 8.2 Is anything in the integration or in the sensor systematic at 200-300 deg/s?

**[measured]** (`im_earth.py` parts 3 and 4, `im_expo_turn.py`)
- Integration: for the frame intervals with a mean rate above 200 deg/s (55-124 per recording) the scheme differs
  from the high-order reference by 2.1-2.7 urad rms, 6.7 at most (0.0004 deg), against 1.2-1.5 urad below 50
  deg/s. Nothing.
- Saturation: the largest rate of imu-right is 324-446 deg/s on its range of 1000. (imu-left reaches 320-455 on a
  range of 500: close, and it is not used.)
- Nonlinearity: the difference of the two gyroscopes about the vertical axis, fitted with `w|w|` and `w^3` terms,
  is -0.05 to -0.27e-3 and +0.05 to +0.31e-3 of the rate at 250 deg/s, none beyond two standard errors (four
  recordings). Two chips of different make would not share a nonlinearity, so the scale of imu-right is linear to
  about 0.3e-3 at these rates: 0.03 deg on a quarter turn.
- g-sensitivity: the same difference regressed on the specific force gives coefficients of 0.2 to 3.4 mrad/s per g,
  each significant within its recording and different from one recording to the next on the same glasses (first row,
  body x: -3.2 +1.8 +3.4; +0.2 +0.4 +0.2; -1.4 +1.0 +1.3; device 2 -0.5 +0.7 +0.6). Not a property of the chips.
  **[reading]** Probably the frame bending with the gait. For imu-right alone the batch's biases bound it at 0.1
  mrad/s per g (8.1).
- **Time.** An image that is late by d against the gyroscope is an attitude disagreement of rate x d at the peak
  of a head motion: 0.25 deg per millisecond at 250 deg/s. On the two daylight recordings where the steps were found
  (R_12, 2_11) the exposure is below 0.1 ms in half of the frames, and by the exposure study's image-pair curve
  the images are then late by 1.3-1.5 ms in the fast head motions: **rate x lateness is 0.25-0.30 deg in the median
  fast motion and 0.43-0.52 deg at the 90th percentile**, the size of the steps. On sequence_4_11 (night, 14 ms)
  and sequence_1_19 (glasses B, 1.5 ms) it is 0.09-0.11 deg. **[reading]** This candidate has the size, the
  conditions (daylight, glasses A, not at night, not on B) and the place (the peak of the rate). **The test in 8.3 does not support it**: correcting the frame
  times by the exposure makes the turns worse. I leave it as the one inertial-side quantity of the right size, not
  as the explanation.

### 8.3 Why following `td` does not help although the images are late

**[measured]** (`im_expo_turn.py`, `im_expo_turn.out`) Inside the 2 s around a fast head motion the exposure changes
by more than a factor of two in 42 % (2_11) and 63 % (R_12) of the cases, and the lateness by the curve with it:
its range inside the window is 0.23 and 0.45 ms in the median, above 0.6 ms in 18 % and 36 %. A `td` state with a
walk of 1e-5 s/sqrt(s) moves by 0.014 ms in 2 s. A constant offset per recording leaves rate x deviation of 0.06-0.08
deg in the median fast motion and 0.12-0.18 deg at the 90th percentile; what changes inside the window is as much
(0.04-0.08 and 0.15-0.18 deg).
**[reading]** So the offset is not a slowly varying quantity: it would be a function of the exposure of each image,
which the camera changes while the head turns towards or away from the light, and a random-walk state lags it.

**The test [measured]** (`im_tde.sh`, `im_tde.py`; tables `out/jobs/im_tt_td*.out`). On the 8 turn-test clips of
R_12_10cp and sequence_2_11 the time of every frame was moved by the lateness of its image (the samples cut again
at the new times through `IMURAW`; the trajectories scored at the original frame times):

| frame times | mean abs. heading-change error [deg] | per full signed turn [deg] |
|---|---|---|
| as recorded (the tool's reference 0.619; through the same `IMURAW` path:) | 0.617 | +0.586 +- 0.155 |
| + the exposure curve minus its long-exposure value (0 to +1.45 ms; 1.4 ms on average) | 0.659 | +0.674 +- 0.174 |
| + the exposure curve itself (+0.5 to +1.95 ms) | 0.660 | +0.676 +- 0.179 |
| + 1 ms for every frame | 0.646 | +0.642 +- 0.166 |

Worse in all three, the exposure-dependent correction no better than the constant. This agrees with the heading
study once the signs are put side by side: its "+1 ms" (`yw_tshift.py`: the samples get the stamp t + 1 ms, the
estimator sees them later, the images are earlier) is the gyroscope read 1 ms **earlier** than the converter puts
it, and that is the direction that improves the turn test (0.438 against 0.509); its "-1 ms" and its `td` state
(0.533 against 0.506) go the way of the three rows above and lose.

**What this leaves [reading].** Every estimate of the time offset says that in daylight the images are late (the
filter's state, the batch, the pseudo ground truth's attitudes, the image pairs; 3.3, 3.4), the 5 s errors agree
(reading the samples earlier costs 0.03 and 7 % of the rotation error on R_01..R_07, later is free, the states gain
0.03; 3.5), and the heading in fast turns wants the opposite. A pure time offset cannot do both. Something that
grows with the image motion is taken for a time offset by every estimator and is not one: the measured positions of
the features lagging or leading in proportion to their image velocity (the tracker, or the image formation at very
short exposure) would be read as a time offset by the rotation and still not be removed by moving the samples,
because it does not act on the gyroscope's side of the turn (where the over-reading scale sits) but on the images'.
This is not determined here and is not an inertial question any more: the IMU's side of the timing is settled (3.2),
and the experiment that would separate the two is on the front end (the same clips with features measured at two
exposures, or with the tracker's lag measured on synthetic motion of real images).
## 9. Files

- Scripts (all `out/jobs/im_*`): `im_common.py` (loaders, the three integration schemes), `im_q1.py` / `im_q1_tab.py`
  (schemes), `im_q2a.py`, `im_q2b.py`, `im_q2c.py`, `im_q2d.py` (timing against the references), `im_jit.py`
  (stamp noise), `im_q3.py`, `im_q3b.py` (noise, bias walks, warm-up), `im_res.py`, `im_res2.py` (factor residuals),
  `im_vrs_temp.py`, `im_q4e.py`, `im_mktemp.py` (temperature), `im_tilt.py`, `im_earth.py`, `im_expo_turn.py`,
  `im_rate.py` (section 8), `im_mkraw.py`, `im_mkdj.py`, `im_tde.py` (inputs of the runs), `im_tab.py`, `im_runs.py`
  (tables of the runs), `im_fig.py` (figures), `im_queue.sh`, `im_turn.sh`, `im_turn2.sh`, `im_tde.sh`, `im_bit.sh`.
  Outputs next to them (`*.out`, `*.npz`), job lists `im_jobs*.txt`, status `im_status.txt`.
- Runs: `out/srif/<seq>_IM<x>.*`. b0, b1 reference (two samples; b0 on the long recordings is the `E2` run, copied:
  the copy gives `E2` to the bit on the short ones); tp, tm samples read 0.5 ms later / earlier; c0 `td`, `ta`
  states; jr0 exact Jacobian; g1 gravity; w1 walks; dj0 regular stamps; gs1 scale as noise; gT, gC, gB gyro scale
  corrected; r0 residual log; f0 focal states (on four recordings the `Kf` run, copied: identical on the fifth),
  fe0 with the Earth rate, fw0 / fwe0 the same with `BGW=5e-6`; n1 unfinished. Turn-test runs
  `out/srif/<seq>_YWIM<x>_c<id>.*` and tables `out/jobs/yw_tt_IM<x>.txt` (the tool's names), `im_tt_*.out`.
- The `IMURAW` files of the runs (`out/jobs/im_raw/`, 3 GB) and the sample caches were removed at the end; the
  scripts above write them again. The clip tracks with moved frame times are in `out/jobs/im_trk/`.
- Palette of the figures: the fixed categorical order of the charting guide; its validator needs `node`, which this
  machine does not have, so it was not run.
