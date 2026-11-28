# The Earth's rotation in the inertial model: is it the steady heading rate?

2026-11-24. Estimator: `srif/core_earth` (copy of `srif/core` as of 15:40 with the Earth terms, binary
`out/jobs/er_bin/v1`; with the switches off identical to `build/srif_u2`), images from the `.vrs` recordings.
Scripts and logs `out/jobs/er_*`, runs `out/srif/*_ER*`, status `out/jobs/er_status.txt`.

Every statement is marked **[measured]** (a number computed here; the script or log is named) or **[reading]** (my
interpretation). Heading errors are "estimate minus reference", positive counter-clockwise seen from above; rates in
deg/min. The Earth's rate is 7.292e-5 rad/s; at the site (47.37 N) its vertical component is 5.366e-5 rad/s =
**+0.1845 deg/min** and its horizontal component, towards north, 4.939e-5 rad/s = 0.1698 deg/min. "Glasses A" = all
recordings but sequence_1_19 / 1_20 ("glasses B"). The steady-rate study (`report/steady_rate.md`) finished while
this one ran; its test (`tools/ratetest.sh`) and its baseline are used in sections 6 and 7.

## 1. Conclusions

1. **No: the Earth's rotation is not the steady heading rate of our filter, in any of its forms.** [measured] On
   the rate test (43 clips, the reference configuration on its stored observations, 6.2) the full rate vector with
   the Coriolis term (north cheated from the survey) changes the heading rate by **-0.004 +- 0.001 deg/min on the
   sunlit recordings of glasses A, -0.002 +- 0.000 on glasses B and -0.024 +- 0.006 at night**; the full-length
   replays on fixed observations (6.1) and the transfer measurement with synthetic rates (section 5) give the same
   picture, and the reversed vector changes the rate by as much with the other sign. The steady rates of the filter
   are many times larger (with the calibration states -0.12 to -0.17 deg/min on the sunlit recordings of A and +0.17
   at night, `calibration_thermal.md` 5.3), and once the row delay of the images is removed a positive baseline is
   left in every class, of which the model takes only a small share (6.3).
2. **The Earth's rotation is in the gyroscope samples, with the expected sign, size and direction.** [measured,
   section 3] A fit of the samples against the reference attitudes finds a rate fixed in the world of
   (east +0.05 +- 0.56, north +5.25 +- 0.55, up +6.74 +- 1.67)e-5 rad/s over eight recordings; the Earth's is (-0.07,
   +4.94, +5.37). North positive on eight of eight. This is the independent check of the sign and of the cheat.
3. **The transfer gain is small by day and several times larger at night.** [measured, section 5] A rate fixed in
   the world about the vertical, added to the recorded gyroscope samples, reaches the heading of the filter only in
   a small part in daylight (sequence_2_11, sequence_1_19) and in a larger part at night (sequence_4_11); the
   response is linear in the size of the rate and steady over twenty minutes, the same with and without calibration
   states, somewhat larger with a smaller bias walk. A rate fixed in the body does not reach the heading (the bias
   takes all of it); a horizontal world-fixed rate does nothing by day and little at night. With the front end in
   the loop the gain is about the same (5.6): the front end is not a second channel.
   **To make the daylight steady rate, a gyroscope-side rate about the vertical would have to be far larger than the
   Earth's.**
4. **The mechanism proposed for it exists, and is small because the tracks live long enough.** [measured, 5.2]
   Step one (a body-fixed bias cannot hold a world-fixed rate when the head tilts): the bias takes the constant part
   and some of the variation, and part of a vertical world-fixed rate is left about the vertical. Step two (the
   heading comes from the gyroscope minus the bias over times longer than the tracks): a small share of what is
   left reaches the heading by day, a large one at night, whatever the bias walk; the share follows the age of the
   points in view (large where nearly all points in view are young, nothing where they live for several
   seconds). The turnover hands the heading to the gyroscope only where the points are young.
5. **The earlier test (`EARTHRATE` of `srif/core_imu`, vertical component) was correct, and its result stands.**
   [measured, section 4] With the states it was run with its trajectory is identical to this model's; a complete
   model moves the rate as little as it did (-0.03 to 0.00 deg/min then). With gyroscope-matrix states that switch
   would have been wrong (the term is missing in the factor); it was not run that way.
6. **The reference does not carry a rotation.** [measured, 7.1] Heading rates taken from positions alone (which are
   the survey: the pseudo ground truth is LV95 minus a constant, 0.06-0.10 m at every control point) equal the
   rates taken from the reference attitudes to 0.003 deg/min in the mean, for our runs and the batch result; the
   batch result does not turn.
7. **What the common baseline is, I do not know; it is not a slow rate error of the gyroscope, fixed in the world
   or in the body.** [measured + reading, section 7] The samples hold the Earth's rate and no further world-fixed
   rate (excess about the vertical +0.05 +- 0.06 deg/min); an attitude-dependent bias is not found either. In our
   filter the baseline is made on the image side or by the estimator; the batch result from the same data has none.
8. **At night the Earth's contribution sits where the night rate is made**, in the slow, head-down phases, with a
   small fraction of that rate's size (7.3): something much larger acts in the same phases.
9. **North** [measured, sections 2 and 8]: established for all eleven recordings with control points to about 1-2
   deg (control points, GPS stream and magnetometer agree; table in section 2). Honestly it can be had from the
   magnetometer or, outdoors, the GPS track, with the filter's own trajectory; gyro-compassing works but poorly.
   None of it is worth building for the heading: the horizontal component does nothing by day and little at night.
10. **Recommendation** (section 9): port the vertical component (one line per sample step, the latitude as the
    only input) because it is exact, free and removes a known part of the night rate (-0.024 deg/min on the night
    clips of the rate test); leave the horizontal component and the Coriolis term as switches without a north
    source. It is not a fix for the steady rate. Guards: the turn test is unchanged; live full-length runs on six
    recordings move within the rounding scatter by day and lower the rate at night; ten of eleven cold starts are
    unchanged. **The eleventh (sequence_4_10) is lost with the full vector unless the start alignment is on** (6.6):
    that start is on the edge for any perturbation of this size, and the terms should go in together with the
    alignment.

## 2. Geometry: the frame of the ground truth, latitude, north of each recording (the cheat)

**The pseudo ground truth is the Swiss national grid LV95 minus a constant.** [measured, `er_geo1.py`, `er_geo1.out`]
The control points (`control_points.json`, key `measurement`) are LV95 coordinates: first number east (2 683 2xx m),
second north (1 247 4xx m), third the height where surveyed. The mean position of the pseudo ground truth
(`pgt.txt`, device frame) over the images that see each tag, against the tag's coordinates:

- `pgt = LV95 - (2683594.42, 1247727.76)` with the same constant on all eleven recordings (per recording within
  +-0.03 m; scatter of the tags inside a recording 0.04-0.08 m);
- a 2D rigid fit LV95 -> pgt has a rotation of -0.006 to +0.015 deg (resolution 0.00-0.02 deg) and a residual of
  0.06-0.10 m; a similarity fit a scale of 0.9997-1.0001.

So the frame of `pgt.txt` / `pgt_imu.txt` is not arbitrary: x is grid east, y grid north, z up. The meridian
convergence of LV95 at the site is +0.81 deg (true north is 0.81 deg counter-clockwise of grid north; computed from
swisstopo's approximate projection formulas by moving a point 100 m north), which I apply. Latitude 47.370 to
47.379 N, longitude 8.542 to 8.552 E (Zurich): the vertical component of the Earth's rate is 5.366e-5 rad/s =
0.1845 deg/min, the horizontal one 4.939e-5 rad/s = 0.1698 deg/min.

**Two checks that use neither the control points nor each other.** [measured, `er_gps.py`, `er_geo2.py`, `er_geo2.out`]

- *GPS stream of the `.vrs`* (stream 281-1, 1 Hz, 400-1700 fixes per recording with a stated accuracy of 3-11 m;
  read with projectaria_tools). Converted to LV95 and fitted to the pseudo ground truth at the same device times:
  rotation -1.7 to +0.6 deg (bootstrap standard error 0.1-0.8 deg), residual 3.6-9.1 m, offset from the control
  points' constant below 5 m.
- *Magnetometer* (stream `mag0`, 10 Hz, uncalibrated). With the reference attitudes R(t) the samples are fitted as
  `m = A R' B + b` (A: sensor frame, scale and soft iron, b: hard iron, B: the field in the world; linear in
  `vec(A) B'`, B from its rank-one factor, 99-100 % of the energy). The field's horizontal direction comes out
  +0.6 to +7.4 deg clockwise of the frame's y axis, its inclination 59-62 deg. [reading] Expected at Zurich: a
  declination of 3-4 deg east minus the convergence, about +2.5 deg, and an inclination of 63-64 deg (values from
  memory; I could not retrieve the current model values); the scatter of a few degrees between recordings and
  between the halves of a recording (-3 to +9 deg) is what streets and buildings do to a compass.

All three agree that the frame's y axis is north within about 1 deg (GPS) and that nothing is rotated or mirrored
(magnetometer: the field points down and north).

**The estimator's world.** Its z axis is the vertical, its yaw is fixed by the attitude of the tracks file's header,
so every run from the same tracks file has the same world. The yaw to the pseudo ground truth was derived twice
[measured, `er_geo1.py`]: from the attitudes (yaw of `R_ref R_est'` over the keyframes of the first 60 s) and from the
positions (2D rigid fit of the horizontal positions over the first 120 s, 300 s, the whole recording) of stored
runs. The switch `EARTHNORTH` (true north in the estimator's world, degrees from world x towards world y) is taken
from the attitudes of the first 60 s; the table gives it from the stored reference runs (`E2`):

| recording | latitude | control points | LV95 -> pgt: rotation (deg) / residual (m) | GPS -> pgt: rotation (deg) / residual (m) | magnetic field: azimuth from y (halves), inclination (deg) | **north in the estimator's world** (attitudes of `E2`, 60 s) |
|---|---|---|---|---|---|---|
| R_11_5cp | 47.3788 | 5 | -0.001 / 0.07 | -1.70 +- 0.82 / 4.9 | +1.4 (+1.5 / +1.0), 62 | **+104.1** |
| R_12_10cp | 47.3779 | 10 | -0.001 / 0.08 | -0.36 +- 0.18 / 4.6 | +5.1 (+8.9 / +2.9), 61 | **-88.4** |
| R_13_15cp | 47.3754 | 15 | +0.015 / 0.07 | -0.08 +- 0.17 / 4.1 | +4.4 (+5.0 / +0.6), 62 | **-157.0** |
| sequence_1_19 | 47.3704 | 14 | -0.006 / 0.10 | -0.60 +- 0.64 / 9.1 | +2.3 (-0.3 / +6.3), 60 | **-152.1** |
| sequence_1_20 | 47.3710 | 13 | +0.010 / 0.06 | -0.39 +- 0.42 / 7.9 | +7.2 (+6.5 / +8.1), 59 | **-146.3** |
| sequence_2_11 | 47.3718 | 17 | -0.002 / 0.09 | +0.60 +- 0.21 / 5.6 | +4.1 (-0.4 / +8.5), 61 | **+162.4** |
| sequence_2_12 | 47.3763 | 20 | +0.002 / 0.07 | -0.14 +- 0.12 / 5.5 | +7.4 (+7.2 / +8.1), 60 | **+66.4** |
| sequence_3_17 | 47.3739 | 27 | -0.004 / 0.10 | +0.58 +- 0.14 / 6.7 | +0.8 (-3.3 / +6.5), 61 | **+0.5** |
| sequence_3_18 | 47.3740 | 24 | +0.002 / 0.09 | +0.35 +- 0.21 / 6.1 | +5.5 (+3.0 / +8.0), 60 | **-27.4** |
| sequence_4_10 | 47.3760 | 16 | +0.007 / 0.10 | +0.15 +- 0.09 / 3.6 | +0.6 (+2.5 / -0.6), 61 | **+25.9** |
| sequence_4_11 | 47.3740 | 15 | -0.003 / 0.09 | -0.33 +- 0.10 / 4.3 | +4.0 (+4.9 / +2.9), 62 | **-118.9** |

- [measured] The derivations from the attitudes and from the positions at the start agree, and so do stored runs
  of different configurations. North is established for all eleven recordings; the uncertainty at the start is
  about 1 deg (GPS check of the frame) plus that of the derivation.
- [measured] The fit over the whole recording differs from the start by up to 8.6 deg on the reference runs: that is
  the heading drift of the estimate, not an uncertainty of north. A north angle fixed at the start is therefore wrong
  by the heading error later in the run: at 8 deg the horizontal component is off by `1 - cos(8 deg)` = 1 % in size
  and 14 % of itself across; this is far below what the measurement of section 6 resolves.
- The platform recordings R_01 .. R_07 have no control points and were not treated.

## 3. The Earth's rotation is in the gyroscope samples: sign, size and north, measured without the estimator

This is the independent check of the sign, and it turned out to be a measurement of north as well.
[measured, `er_gc.py`, `er_gc.out`, `er_gc_sum.py`]

The gyroscope (`raw/imu0/data.csv`, 1 kHz, factory-rectified) is integrated between consecutive reference attitudes
(20 Hz batch result, the keyframes of the pseudo ground truth for R_13 and sequence_4_10; all in the frame of the
pseudo ground truth; sequence_2_12, 3_17 and 3_18 are not in this fit). The difference of the two rotation vectors of each step,
turned into the world and summed over a window of 20 s, is fitted over all windows of a recording as

    sum R_j d_j  =  [sum R_j dt] b(t)  +  T w  +  [sum R_j (phi_j x .)] S  -  (reference error at the end - at the start)

with b a bias fixed in the body (piecewise linear in time, a knot every 120 s), S a constant 3 x 3 error of the
gyroscope matrix, and **w a rate that is constant in the world**. What separates w from the bias is that the head
turns: the horizontal part of w needs the heading to change (tens of turns per recording), the vertical part needs
the head to tilt.

| recording (reference) | windows | w east | w north | w up (1e-5 rad/s) | gyroscope matrix found, diagonal (1e-3) |
|---|---|---|---|---|---|
| R_11_5cp (batch) | 23 | -0.63 +- 2.23 | +8.08 +- 2.69 | +13.50 +- 5.61 | 1.87 2.14 1.01 |
| R_12_10cp (batch) | 50 | +0.03 +- 1.31 | +4.32 +- 1.27 | +8.37 +- 3.49 | 1.74 1.97 1.22 |
| R_13_15cp (pgt) | 69 | -3.85 +- 3.01 | +4.58 +- 3.03 | +9.13 +- 8.22 | 1.89 2.01 1.41 |
| sequence_1_19 (batch) | 45 | -1.40 +- 1.60 | +3.65 +- 1.55 | +2.66 +- 4.60 | -1.32 -0.24 -2.62 |
| sequence_1_20 (batch) | 50 | +1.52 +- 1.27 | +6.67 +- 1.20 | +7.01 +- 4.34 | -1.14 0.58 -2.10 |
| sequence_2_11 (batch) | 59 | +0.99 +- 1.16 | +5.02 +- 1.14 | +5.41 +- 4.38 | 0.08 0.36 1.39 |
| sequence_4_10 (pgt) | 70 | -4.50 +- 4.83 | +10.70 +- 4.96 | +1.09 +- 13.99 | 0.80 1.60 2.06 |
| sequence_4_11 (batch) | 56 | -0.49 +- 1.43 | +5.02 +- 1.46 | +5.22 +- 3.76 | 1.57 1.53 1.54 |
| **weighted mean of the eight** (inverse variance) | | **+0.05 +- 0.56** | **+5.25 +- 0.55** | **+6.74 +- 1.67** | |
| **the Earth at 47.37 N in this frame** | | **-0.07** | **+4.94** | **+5.37** | |

- [measured] **A rate fixed in the world, pointing north and up, of the size of the Earth's rate, is in the samples
  of every recording**: the north component is positive on eight of eight (+3.6 to +10.7), the east component
  scatters about zero, and the pooled vector is (+0.05 +- 0.56, +5.25 +- 0.55, +6.74 +- 1.67)e-5 rad/s against the
  Earth's (-0.07, +4.94, +5.37): the horizontal part is found at nine standard errors, 6 % above its nominal size
  and about +1.4 deg (+-6 deg) from the frame's north; the vertical part at 4 standard errors, within one of its
  nominal size. The scatter of the recordings agrees with the formal errors (chi2 per degree of freedom 0.4-0.8).
- [measured] The gyroscope matrix the same fit finds is the batch system's (glasses A cold +1.5 to +2.1e-3,
  sequence_2_11 warm +0.1 / +0.4 / +1.4e-3, glasses B -1.3 / -0.2 / -2.6e-3: `yaw_drift.md` 3.2), which says the fit
  measures what it claims to. Without the matrix the horizontal part is the same within the errors and the vertical part
  is contaminated by scale times net rotation: the matrix must be in the fit.
- [reading] This settles three things at once: the sign convention of the model (`w_meas = w + R' w_E + bg`, `w_E`
  towards the celestial pole: north and up in the northern hemisphere), the frame of the cheat (y is north; a frame
  rotated by 90 deg or mirrored would show here), and that the sensor is good enough to see 5e-5 rad/s in the mean
  over 15-30 minutes when good attitudes are available. The earlier study's statement that "neither the batch's
  biases nor the filter's are quiet enough to show 5e-5 rad/s" is true of the bias states sample by sample and
  not of a fit of a world-fixed vector over a whole recording.
- [reading] What the references are: products of estimators that use this same gyroscope with their own bias
  states and (as far as I know) no Earth rate in their model. Their relative rotation over 20 s is nevertheless
  right to about 1 mrad (the residual of the fit, 1.1-2.1 mrad per window; 3-5 mrad against the sparse keyframes),
  because it is tied to the images; whatever those estimators did with the Earth's rate (their bias states absorbed
  it) does not matter to this fit, which uses their attitudes only.

## 4. The model in `srif/core_earth`, and its checks

The world frame of the estimator is fixed to the Earth, z along the plumb line. In it

    w_meas = w + R' w_E + bg                (the gyroscope measures the rate against inertial space)
    v'     = R (a_meas - ba) + g - 2 w_E x v    (Coriolis; g is the gravity of the plumb line)

with `w_E = 7.292115e-5 (cos(lat) north + sin(lat) up)` rad/s. [reading] The centrifugal acceleration is not a
separate term: it is part of the gravity vector that defines the vertical (`GRAVITY=9.806` is already the local
value), and its change along a path is 5e-6 m/s2 per kilometre (the gravity vector itself turns by 1.6e-7 rad per
metre walked, 1.5e-6 m/s2 per metre, which no local-frame VIO models; the unit test below shows it: 1.4 cm after 30 s
and 54 m).

**Where it is applied.** The filter does not use pre-integrated factors between frames: the factor between two
consecutive frames is made by propagating the state of the older frame through the samples, in `nav::predict` (mean
and covariance of a new frame, residuals), `nav::transition` (Jacobian and predicted state of `Win::imu_lin`) and
`calx::transition_cal` (the same with the inertial calibration states, `Win::imu_lin_c`). In each of the three the
sample step now uses `w_meas - bg - R' w_E` with R at the start of the step, and adds `-2 w_E x v` with v at the start
of the step. [reading] The attitude inside an interval is therefore available at every 1 ms sample and nothing had
to be approximated beyond holding it over one sample (rate x 1 ms x 7e-5 rad/s: below 1e-9 rad/s). The lifted links
(`nav::make_link`, `back_link`, used by `lift.rs`) take their rotation, velocity and position deltas from the states
of the two frames and use the pre-integration (`make_pre`) only for the bias Jacobian: they need nothing.
`start::back_fill` (poses before a later first frame) was left without the terms (7e-5 rad/s over at most 2 s);
the start alignment (`via`) propagates with `predict` and has them.

**Jacobians.** The dependence of `R' w_E` on the attitude and of the Coriolis term on the velocity adds
`-dt Jr [R' w_E]x` to the attitude block of the one-sample transition and `-2 dt [w_E]x` to its velocity block
(`nav::earth_f`): 7e-5 x 0.1 s = 7e-6 relative over a frame interval. It is implemented behind `EARTHJAC=1` (off by
default; the fast row product `mul_f_rows` assumes an identity velocity block, so the switch takes the general
product) and tested (below). Whether it matters: section 6.4 (it does not).

**Switches** (all off by default; table in section 10): `EARTHLAT`, `EARTHNORTH`, `EARTHV=0`, `EARTHH=0`, `EARTHCOR`,
`EARTHSCALE`, `EARTHFLIP`, `EARTHW`, `EARTHJAC`; for the transfer experiment `GINJW`, `GINJATT`, `GINJB`.

**Checks.**

1. *Switches off: the copy is the current core.* [measured, `er_bit.sh`, `er_bit.out`] 300 frames of R_01_easy
   against `build/srif_u2`, images from the `.vrs`: trajectory without the wall-time column, observation log
   (6 999 529 bytes) and log lines identical in the reference configuration; trajectory, observation log, log lines
   and state log identical in the calibrated configuration (which goes through `transition_cal`). The full-length
   calibrated baselines run here (`ERn`: sequence_2_11, 4_11, 1_19; 1 thread, `.vrs` images) have trajectories
   identical to the thermal study's stored runs `TCtmjwcb` (PNG images, another binary and thread count) in every
   column but the wall time (`er_copyn.out`); for the other eight recordings the stored run is therefore used as
   the baseline.
2. *Sign and size from first principles, independent of the estimator.* [measured, unit test
   `nav::tests::earth_terms_against_inertial_space`, `er_build_test.log`] A body moves in a frame that turns with the
   Earth; the motion is simulated in **inertial space** (`r_I = C(t) (r0 + Q p(t))`, `R_I = C(t) Q R(t)`, C the
   rotation about the Earth's axis, counter-clockwise seen from above the north pole, central gravity; the
   accelerations by the product rule alone, no Coriolis formula), the samples are what the sensors measure there, and
   the world frame is built from the plumb line of the site with north at 0, 70 and 200 deg from x. Over 30 s at up to
   2 m/s and 0.5 rad/s: with both terms the attitude is right to 4e-7 rad and the position to 1.4 cm (the turning of
   the gravity vector along 54 m); without the Coriolis term the position is off by the double integral of
   `+2 w_E x v` (0.10-0.13 m; the difference to it below 5 %); without the gyroscope term the attitude is off by
   `+w_E t` in the world, its vertical component +1.61e-3 rad after 30 s: **an uncompensated estimate turns
   counter-clockwise seen from above in the northern hemisphere, +0.185 deg/min at this latitude if nothing absorbs
   it**. `earth_vec(lat, north)` equals the axis expressed in that world to 1e-12.
3. *Jacobian.* [measured, unit test `earth_transition_is_the_derivative_of_predict`] With a rate 1000 times the
   Earth's, `transition` with `earth_jac` is the finite-difference derivative of `predict` to 5.4e-6; without it the
   largest column error is 0.94 (the test requires that it shows).
4. *Sign and size in the recorded data*: section 3.
5. *In the estimator, end to end*: a synthetic world-fixed rate added to the samples through the reference
   attitudes and removed again by the model (`EARTHW`): section 5.3.

**The earlier implementation (`srif/core_imu`, `EARTHRATE`).** [measured, `er_imucmp.sh`, `er_imucmp.out`] Same sign,
same vector (vertical component; `EARTHNORTH` for the horizontal one), in `predict` and `transition` only. With
focal states (`CAL=r0t0r1t1i0i1 CALINT=f`, the configuration it was run in) its trajectory over 300 frames is
**identical** to this crate's with the same vector (`EARTHW=0,0,5.365120128e-5`); both differ from the switch off. So
the earlier test was correct, and its result (the vertical component moves the steady rate by -0.03 to 0.00
deg/min) stands. With gyroscope-matrix states (`gm`, today's calibrated configuration) the two differ: `core_imu`
has the term in the prediction of a new frame but not in the factor (`transition_cal`), so there its switch would
have been wrong. It was never run that way.

## 5. How much of a world-fixed rate reaches the heading (the transfer measurement)

**Method.** [measured, `er_mkt.py` / `er_mkq.py`, `er_tgain.py`, `er_tgain.out`, `er_tmech.py`] A synthetic rate is
added to the recorded gyroscope samples when the tracks file is read (`GINJW`: constant in the world, turned into
the body with the 20 Hz reference attitudes of `er_att/<seq>.txt`, batch result in the frame of the pseudo ground
truth; `GINJB`: constant in the body). Every run is a replay on the **fixed observations** of the calibrated
full-length baseline (`ERn`, the configuration of `calibration_thermal.md` 6.1; front end in the loop when the log
was written), so two runs of a pair differ by the injected rate and nothing else; the replays are deterministic.
The response is the yaw of `R_run R_base'` against time, its slope over t > 60 s; the gain is that slope over the
injected rate; pairs of opposite sign give the odd (linear) part. Sizes are multiples of the Earth's own components
(V = 5.366e-5 rad/s = 0.1845 deg/min about the vertical, H = 4.939e-5 rad/s = 0.1698 deg/min horizontal). Three
recordings, the first ten minutes of each (6000 frames): sequence_2_11 (glasses A, sun), sequence_4_11 (glasses A,
night), sequence_1_19 (glasses B, winter afternoon).

### 5.1 The gain

Injected: about the world's vertical at 1, 5 and 20 times V; along the world's north at 5 and 20 times H; constant
in the body; the vertical one also with bias walks of 5e-6 and 1e-6 (default 2.2e-5) and in the reference
configuration (no focal / gyroscope states).

- [measured] **A rate fixed in the world about the vertical reaches the heading with a small gain in daylight and a
  gain several times larger at night.** The response is linear (the gains at 1, 5 and 20 times the Earth's size
  agree; the even part of a pair is small against the odd part) and steady (first / second half of the ten
  minutes, and section 5.4 for twenty minutes).
- [measured] **A rate fixed in the body does not reach the heading at all**: the bias state takes all of it.
- [measured] A horizontal world-fixed rate does nothing to the heading in daylight and has a small cross-talk at
  night (north); the tilt it causes is negligible at the Earth's size.
- [measured] The calibration states make no difference. A smaller bias walk raises the gain somewhat and no further.
- **What rate would produce our steady rates.** [reading of the measured gains] The daylight steady rate would need
  a world-fixed rate about the vertical many times the Earth's vertical component, as large as the whole gyroscope
  bias; the night rate one several times the Earth's. And a rate that is fixed in the body would need to be
  infinite. **No slowly varying error of the gyroscope's rate of any plausible size makes the daylight rate;
  whatever makes it enters through the images** (or through a gyroscope error that is neither slow nor fixed in a
  frame, such as a scale error in fast motion, which is the turn term and is fitted separately).

### 5.2 The two steps of the mechanism, measured separately

The argument to be tested has two steps: (1) a bias that is fixed in the body cannot represent a rate that is fixed
in the world when the head tilts; (2) over times longer than the life of the point tracks the heading comes from
the integrated gyroscope minus the bias, so what the bias cannot represent goes into the heading.

**Step 1 is there.** [measured, `er_tgain.py`: regression of the difference of the bias states of a run and its base
on the injected rate seen in the body, `W u(t)`; `er_tmech.py`] The head attitude, from the reference attitudes:

| | sequence_2_11 | sequence_4_11 | sequence_1_19 |
|---|---|---|---|
| head: length of the mean of "up" in the body, median / 90 % angle from it | 0.80, 27 / 60 deg | 0.76, 31 / 66 deg | 0.83, 26 / 54 deg |
| share of a vertical world-fixed rate a constant bias would leave about the vertical (`1 - |mean of up|^2`) | 0.38 | 0.43 | 0.32 |

The bias of the filter holds the constant part of the injected rate (`W u_mean`) and follows part of its variation
(`W (u(t) - u_mean)`); what it leaves about the vertical is less than a constant bias would leave, and more with a
stiffer bias. The earlier study's lag model has this right.

**Step 2 is mostly not there in daylight, and half there at night.** [measured, `er_tmech.py`, `er_tmech.out`,
`er_tmech_var.out`, `er_tracks.py` on the observation logs]

- [measured] The share of what the bias leaves that reaches the heading is small on sequence_2_11 and
  sequence_1_19 and large on sequence_4_11, and it does not depend on the bias walk or on the calibration states:
  it is a property of how the images and the gyroscope share the heading. The gain is the product of the two steps.
- [measured] **The share that passes follows the age of the points in view**, within a recording and across the
  three: large where the points in view are young, small where most of them live for a
  few seconds, nothing where they live longer (terciles of 10 s pieces, monotone inside each recording). The response
  rate of a 10 s piece correlates with what the bias leaves in it and negatively with the age of its oldest point.
- [reading] So the mechanism is real, and its size is set by the turnover exactly as the argument says: where the
  tracks are young the gyroscope carries the heading. What the argument overestimates is how young they are in
  daylight. A chain of overlapping tracks hands the heading from one generation of points to the next without the
  gyroscope: a gyroscope rate error is contradicted by every pair of frames that share points, however old the
  points are, and the estimator settles the contradiction in favour of the images whenever a few points live for
  two or three seconds. At night (exposure 14 ms, more points made and lost per frame) many frames have no old point
  and the hand-over fails often.
- [reading] This also says where a gyroscope-side error could matter: at night, and in the pieces of a daylight
  recording where the points are young (fast head motion, looking down at a tag at arm's length). That is where
  the turn term lives too.

### 5.3 The model removes what the injection adds

[measured, runs `ERTcv`, `ERTch` on sequence_2_11] The +20 x V vertical injection (through the reference attitudes)
compensated inside the estimator by `EARTHW=0,0,1.073e-3` (through the estimator's own attitudes), and the +20 x H
north injection compensated by the same vector turned into the estimator's world with the yaw of section 2: the
compensated runs are the base run again in heading, tilt, position and bias, where the uncompensated ones turn,
move and shift the bias by the constant part of the injected rate. The term in the estimator has the right sign, the
right frame (world, not body) and, for the horizontal part, the right yaw. This is check 5 of section 4, and it is
independent of the Earth: the injection goes through the batch attitudes, the compensation through the filter's.

### 5.4 Steadiness over a whole recording

[measured, `ERTFvp5` / `ERTFvm5` against `ERTFb`, sequence_2_11, 19.8 min] Vertical, +-5 x V over the whole
recording: the response is a rate and stays one, the same for both signs; it does not grow towards the gyroscope's
value with time (the second half of this recording has the fast head-down pieces, where the bias leaves more).

### 5.5 The other horizontal direction

[measured] At night the cross-talk of a horizontal rate depends on its direction (sequence_4_11: larger for north
than for east). [reading] It is the bias holding a value learned at one heading and head attitude while the head is
at another (the lag model gives the same order and sign): it has no fixed sign across recordings.

### 5.6 With the front end in the loop

The replays hold the observations fixed. If the front end leaned on the inertial prediction (points found where
the gyroscope says they are), the gyroscope's rate would enter the observations themselves, and the replays would
not show it. [measured, runs `ERLvp20` / `ERLvm20`: the +-20 x V vertical injection with the front end in the loop,
images from the `.vrs`, first ten minutes; `er_pair_ERLvm20.out`] On sequence_2_11 (sun) the gain with the front end
in the loop is that on fixed observations; on sequence_4_11 (night) it is somewhat larger. The front end is not
a second channel. (Single pairs of live runs: two runs of a pair differ by 40 times the Earth's rate, far above the
rounding scatter of live runs.) The rate test with images (section 6.5) says the same at the Earth's own size.

## 6. The measurement with the cheat: the Earth model in the estimator

Latitude and north of section 2 (`er_north.txt`), binary `er_bin/v1`. Configurations: nothing; vertical component
(`EARTHLAT`); full vector (`+ EARTHNORTH`); full vector + Coriolis (`+ EARTHCOR=1`); full vector with the sign
reversed (`EARTHFLIP=1`: the control, the estimator then sees two Earth rates).

The transfer measurement (section 5) says beforehand what to expect: a few thousandths of a deg/min by day and a few
hundredths at night for one uncompensated Earth rate. A live run changes by +-0.05 deg/min between rounding
samples, so the comparison of configurations is made where it can be resolved, on **fixed observations** (replays
are exactly reproducible, section 5), in three places: full-length replays (6.1), the rate test on its 43 clips
(6.2, 6.3); the front end in the loop comes after (6.5, 6.6).

### 6.1 Full length, on the observations of the calibrated baseline

[measured, `er_pair.py`, `er_pair_ERTFb.out`, `er_win.py`, `er_win_ERTFb.out`, `er_pair_ERPn.out`, `er_win_ERPn.out`]
Calibrated configuration, replays of the observation log of the live baseline `ERn` on sequence_2_11, 4_11 and 1_19,
and of a live run with the full vector and the start alignment (`ERfcV`) on sequence_4_10; the rate b and the turn
term k of the yaw study's fit over 30 s windows.

- [measured] By day and on glasses B the Earth terms change the heading rate by a few thousandths of a deg/min, at
  night (sequence_4_11, 4_10) by a few hundredths; the reversed vector changes it by as much with the other sign;
  the Coriolis term alone does nothing; k does not move. The transfer gains of section 5 predict the same.
- [measured] Without the model the gyroscope bias state carries minus the mean of the Earth's rate in the body; with
  the model it moves by that amount.
- [measured] At night the model lowers the heading error at the end of the recording and the position error on
  fixed observations; the reversed vector raises them. The two night recordings agree. The 5 s error does not move.
- The same in the reference configuration (no focal / gyroscope states; `ERTFRb`, `ERTFRfc`).

### 6.2 The rate test on its stored observations

[measured, `tools/ratetest.sh` with `OBSFROM=`, `BIN=out/jobs/er_wrap.sh`; tables `out/jobs/sr_tt_ER*.txt`,
`er_rate.log`] 43 clips of 71 s without net rotation on nine recordings; strata S (20 clips, sunlit recordings of
glasses A, short exposure), L (3, the same in the shade), D (4, R_12), N (8, night), B (8, glasses B). The steady-rate
study validated it for paired differences (rounding scatter of a stratum mean 0.008-0.035 with images, exactly
reproducible on stored observations). Paired difference to the baseline, clip by clip, mean +- standard error
(deg/min):

| observations, calibration | model | S | L | D | N | B |
|---|---|---|---|---|---|---|
| reference observations, reference configuration (baseline `rp`) | full vector + Coriolis | -0.004 +- 0.001 | -0.002 +- 0.001 | +0.000 +- 0.001 | -0.024 +- 0.006 | -0.002 +- 0.000 |

With the thermal law pinned on the same observations the changes are the same within their standard errors.

### 6.3 On the observations with the row delay removed: the clean baseline

[measured] The steady-rate study's cleanest place: its stored reference observations with the row-dependent delay
of the images taken out (its tool `sr_obsmod.py`, unchanged, `skew:pls:-0.65`), thermal law pinned; my regenerated
observations and my binary reproduce its table `ffrm65` exactly.

- [measured] **The full Earth model does not take the baseline to zero.** It takes a small share of it away on the
  sunlit clips and on glasses B and a larger one at night, about as much as on the reference observations (6.2),
  and the reversed vector adds exactly as much. The vertical component does most of it; the horizontal component
  adds a little at night and nothing elsewhere, the Coriolis term nothing anywhere.
- [measured] The three measurements agree: transfer gain x the Earth's size, full-length replays, rate test.

### 6.4 The derivatives of the Earth terms, and the Coriolis term

[measured, sequence_2_11 full length] `EARTHJAC=1` against the same run without: no measurable change of the
heading rate, the position or the bias states. The Jacobian of the Earth terms does not matter at 7e-5 rad/s. The
Coriolis term alone: nothing on sequence_2_11, a small change on sequence_4_11; the accelerometer bias state moves by
about its size. [reading] 2 x 5.4e-5 x 1.5 m/s = 1.6e-4 m/s2 to the right of the path is, in the body of a walker,
nearly a constant, and the accelerometer bias (walk 8.6e-4 m/s2 per root second) holds it.

### 6.5 With the front end in the loop: the rate test with images

[measured, `tools/ratetest.sh ERffifc VRS=1 CMP=ffi`; table `out/jobs/sr_tt_ERffifc.txt`] Thermal law pinned, images
from the `.vrs`, 43 clips, full vector + Coriolis against the steady-rate study's run with images (`ffi`). With
images every run is a new rounding sample of the front end: by day the changes are of the size of a rounding sample
of that test, at night they are those of the fixed observations. [reading] Nothing here suggests an effect of the
Earth terms through the front end; had the baseline been the Earth's rate, every stratum would have moved by the
whole of it.

### 6.6 Full-length runs with the front end in the loop, the start, the turn test

**Full length, live** [measured, `er_win.py`, `er_win_ERn.out`, `er_win_ERnV.out`, `er_score.log`; images from the
`.vrs`, 1 thread] Calibrated configuration without the Earth terms (`ERn`) and with the full vector + Coriolis
(`ERfc`), on six recordings (sequence_2_11, 2_12, 3_17, 4_11, 4_10 with the start alignment, 1_19), one live run
each.

- [measured] On the four daylight recordings nothing moves beyond the rounding samples of the baseline (rate, turn
  term, heading error, 5 s error, ATE, score), except one recording whose change is not seen on fixed observations
  (the front end's rounding: no second live sample of it).
- [measured] On the two night recordings the rate falls by about what the fixed observations show, and the heading
  error at the end and the position error fall; one live run each: the direction and the size of the rate change
  are those of the fixed observations, the rest is not established beyond that.

**The start: one recording loses its cold start with the full vector.** [measured, `er_start.sh`, `er_start2.sh`,
`er_start3.sh`; `er_start.out`, `er_start3.out`; calibrated configuration, first 300-400 frames] The live run of
sequence_4_10 with the full vector + Coriolis and the reference start (attitude from the accelerometer, zero
velocity) ran away in the first seconds, in both rounding samples tried and with the full vector without Coriolis.
The vertical component alone, at half and at double size, the Coriolis term alone, the reversed vector, body-fixed
rates of the Earth's size added to the gyroscope samples and a change of gravity of 1e-4 m/s2 did not lose it, with
many more refused steps than the start without any term in most of them. **With the start alignment** (`VIA=10
VIAT=5 VIAFIT=5`) the start holds with and without the terms. The other ten recordings start the same with and
without the terms (`er_start3.out`). [reading] This start is on the edge: the alignment finds the wearer walking at
the first frame, which the zero-velocity start contradicts, and a perturbation of 5e-5 rad/s (the Earth's or a plain
bias error) turns one refused step into many; the full vector happens to tip it over, where bias perturbations of
the same size did not. I do not read it as an error of the model (the model is exact on fixed observations, section
5.3, and harmless on ten starts), but it is a fact: **the terms should go in together with the start alignment**,
which the start-up study recommends anyway and which holds this start with them.

**The turn test as a guard.** [measured, `tools/turntest.sh`, 28 clips, calibrated configuration with the
cold-start procedure in each clip; tables `out/jobs/yw_tt_ERn.txt`, `yw_tt_ERfc.txt`] The mean heading-change error
and the per-turn terms of both pairs of glasses are the same without and with the full vector + Coriolis, within
the rounding scatter; no clip ran away. Nothing changes.

## 7. The common baseline and the reference

The steady-rate study (`report/steady_rate.md`, finished while this one ran) found that once the row delay of the
images is taken out of the observations every class of recordings turns at a positive rate of about the same size,
and asked whether that is the Earth's rotation (+0.185 deg/min about the vertical). Section 6.3 answers for our
filter: **no; the full model takes a small share of it away.** What follows is what else was checked.

### 7.1 The reference does not carry a rotation of its frame

[measured, `er_posrate.py`, `er_posrate.out`] All rates of the studies are measured against the *attitudes* of the
pseudo ground truth (or of the batch result brought to its frame). Its *positions* are the survey
(section 2: 0.06-0.10 m at every control point, 5-27 per recording, no rotation). A heading rate can be measured
from positions alone: the angle between the displacement of a trajectory and of the reference over every 10 s step
in which the wearer moves more than 4 m, against time. If the reference attitudes turned against the reference
positions, the two rates would differ by that amount for every trajectory alike.

| trajectory | recordings | heading rate from attitudes (deg/min, mean) | from positions | positions - attitudes |
|---|---|---|---|---|
| batch result | 6 | +0.005 | +0.002 | -0.003 +- 0.004 |
| ours, reference configuration (`E2`) | 11 | -0.098 | -0.098 | -0.000 +- 0.003 |

(plain slopes of the heading error against time, turn term not removed.) **The two agree to 0.003 deg/min in the
mean for every trajectory.** The attitudes of the pseudo ground truth are consistent with its positions, and its
positions are surveyed: the reference frame does not turn. What the studies measure against it is real: the batch
result does not turn against the survey.

A second, weaker check [measured, section 3]: against the reference attitudes the gyroscope holds a world-fixed
vertical rate of +6.7 +- 1.7e-5 rad/s where the Earth's is +5.37. If the references turned at -0.16 deg/min (which
would make every estimate look +0.16) the fit would give +10.0.

### 7.2 What the gyroscope side can and cannot be

- [measured] The gyroscope samples contain the Earth's rate and no other world-fixed rate: the excess about the
  vertical over the Earth's is +1.4 +- 1.7e-5 rad/s = +0.05 +- 0.06 deg/min (section 3), of which the filter would
  pass only the small share of section 5.
- [measured, `er_gc.py G=1`, `er_gsens.out`] An attitude-dependent bias (a sensitivity of the gyroscope to the
  specific force: `bg = b(t) + G u`, u the vertical in the body) fitted alongside: no entry of G is significant or
  repeats between recordings, and what such a G would leave about the vertical beyond a constant bias is small in
  the mean, before the share that passes. The horizontal Earth component is unchanged by adding G (north positive on
  every recording).
- [measured, `er_ng.sh`; rate test on the observations with the row delay removed, full vector + Coriolis on, paired
  against the same with the nominal gyroscope noise] The weight of the gyroscope changed by a factor of ten each way
  (`NG=0.3`: noise density x 0.3; `NG=3`): the baseline hardly responds. [reading] The signs of the changes are
  indications only: by day the baseline shrinks when the gyroscope counts more and grows when it counts less, as an
  image-side rate would; at night it is the other way round.
- [reading] With the transfer gains of section 5 a gyroscope-side origin of the baseline needs an unabsorbed
  world-fixed vertical rate many times the Earth's. It is not in the samples. In our filter the baseline is
  therefore made on the image side or by the estimator's structure. The batch result, from the same images and the
  same gyroscope, has no rate: it is not a property of the data.

### 7.3 The standing phases at night

The steady-rate study found the night rate made while the wearer stands. When the head is still the Earth's rate is
constant in the body and a bias absorbs all of it; but "standing" at a tag is looking down and around. [measured,
`er_rest.py`, `er_rest.out`: full-length replays of sequence_4_11, the heading made by one uncompensated Earth rate =
half the difference of the runs with the vector reversed and compensated, summed over 1 s steps by class of the
base run, by speed and by the angle of the head from its mean attitude]

- [measured] The Earth's contribution has the same pattern as the night rate (largest in the slow steps and with the
  head down: there the bias leaves most and the points are youngest) and **a small fraction of its size**. On
  sequence_2_11 it is near zero in every class.
- [reading] So the rate at rest does not contradict the mechanism (it is where a world-fixed gyroscope rate would
  show), and it rules the Earth out by size: something much larger acts in the same phases. A gyroscope-side cause
  would need a rate about the vertical in those phases that the bias does not hold, many times the Earth's;
  section 7.2 does not find it in the mean of the recording (I did not fit it for the head-down phases alone). The
  other reading is that it is not the gyroscope at all: in those phases the points are young, and whatever the
  images do wrong there is not corrected by old points either. I cannot decide between the two.

## 8. How to get north honestly

Not implemented in the estimator; the three sources were measured off line with the estimator's own trajectory in
place of the ground truth (the calibrated baseline `ERn`), against the cheat of section 2.

| source | what it needs | how |
|---|---|---|
| **magnetometer** (`mag0`, 10 Hz) | the filter's attitudes; hard and soft iron fitted from the recording itself; the declination (3.5 deg east assumed) | [measured, `er_geo3.py`] `m = A R' B + b` with R the estimator's attitudes, B from the rank-one factor, as section 2 |
| **GPS track** (1 Hz, 3-11 m stated accuracy) | reception (all eleven recordings have fixes; on three the first fix comes late); the filter's positions | [measured, `er_geo3.py`] 2D rigid fit of the estimated horizontal positions to the fixes |
| **gyro-compassing** (the horizontal Earth rate itself) | nothing but the filter's attitudes and the gyroscope | [measured, `er_gc.py ref=est:ERn`, `er_gc_est.out`, `er_gc_est_prefix.out`] the fit of section 3 with the estimator's attitudes |

- [measured] The magnetometer and, outdoors after a few minutes, the GPS track give north to a few degrees with the
  filter's own trajectory. Gyro-compassing gives it only after a whole recording, and coarsely; on the night
  recording with sparse attitudes not at all.
- [measured] The horizontal component is observable from the gyroscope alone, which I did not expect from the
  earlier study's argument (two slowly varying states against a bias that moves by six Earth rates per kelvin). It
  is observable because it is fixed in the world while the head turns through all headings every few seconds, and a
  bias cannot follow that; the fit needs the gyroscope matrix (or the calibration states) alongside. But it is the
  weakest of the three sources by far: after five or ten minutes the direction is not determined.
- [reading] As a state of the filter it would be two numbers (the horizontal rate in the world, or one angle, since
  the size is known from the latitude) with a prior at zero knowledge and no walk. Its only coupling to the rest of
  the state is through the gyroscope bias, which absorbs the part of it that does not vary (section 5): the state
  would converge at the pace of the off-line fit at best.
- [reading] If north were wanted, the order is: magnetometer (always there, needs a fit of hard and soft iron that
  the filter's own attitudes support, and the declination from a model), GPS when outdoors (nothing indoors),
  gyro-compassing never. The latitude is needed to 5 deg only (the vertical component changes by 1.6 % per degree
  at 47 N) and can come from one GPS fix or be a constant of the deployment.
- **It is not worth it for the heading.** Section 5: in this filter the horizontal component does nothing to the
  heading in daylight and little at night, less than the vertical one (which needs no north, only the latitude).
  Section 6: with north given for free the full model changes nothing that can be measured beyond the vertical
  component's share.

## 9. Recommendation

1. **Port the vertical component into `srif/core` and switch it on wherever a latitude is known** (`EARTHLAT`; for
   the Aria recordings 47.4, or one GPS fix; an error of 5 deg of latitude is 8 % of the term). Reasons: it is
   exact physics with no state and no tuning; it costs one rotation of a constant vector per inertial sample
   (not measurable in the run time); it is correct in sign and size against first principles and against the data
   (sections 3, 4); it removes a known part of the night rate (-0.024 +- 0.006 deg/min on the night clips of the
   rate test, 6.2; the position error at night falls on fixed observations, 6.1); and it takes the mean of the
   Earth's rate in the body out of the gyroscope bias state, which matters to anyone who fits thermal laws to that
   state.
   **It is not a fix for the steady rate**: -0.004 deg/min on the sunlit clips, where the rate is -0.12 to -0.17 with
   the calibration states, and nothing that a benchmark score will show by day (section 6.6).
   **Switch it on together with the start alignment** (`VIA=10 VIAT=5 VIAFIT=5`): without it the full vector lost
   the cold start of sequence_4_10 (the vertical component alone held it, with many more refused steps than the
   baseline); with it that start is as good as without the terms. Ten other cold starts do not react.
2. **Leave the horizontal component and the Coriolis term as switches, without a source of north.** With north
   from the survey they add little at night and nothing by day; the Coriolis term is absorbed by the accelerometer
   bias. If north is ever wanted for another reason the magnetometer gives it with the filter's own attitudes
   (section 8); the horizontal component is then free.
3. **Do not add states for it** (gyro-compassing): a whole recording for a coarse north, for a term that does
   nothing.
4. **Do not look for the steady rate, or for the common baseline, on the gyroscope side.** The transfer gain (small
   by day) means that no slow gyroscope error of a plausible size reaches the heading in daylight; the fit of section
   3 finds no world-fixed rate in the samples beyond the Earth's; a body-fixed one is absorbed completely. What is
   left is the image side: the row-time model of the sibling studies for the sunlit rate, and for the baseline
   whatever the batch system does differently with the same images (it has no rate).
5. **Where the gyroscope does carry the heading (night, young tracks), longer-lived points are the lever**, not a
   better gyroscope model: the share of a gyroscope-side error that passes falls from large to nothing as the age
   of the points in view grows to several seconds (section 5.2).

**Cost of the port**: `nav.rs` (two lines in each of `predict` and `transition`, the fields of `Inertial`),
`calx.rs` (two lines in `transition_cal`), `io.rs` (reading the switch); section 10. With the switch off the code
computes what it did (verified to the bit).

**What remains unexplained**: the common baseline (after the row delay is removed), the night rate in the slow
head-down phases (much larger than what the Earth gives there) (section 11).

## 10. Switches and code changes in `srif/core_earth` (for porting)

`srif/core_earth` is `srif/core` as of 2026-11-24 15:40 (it has the start alignment, the calibration start and the
optional `.vrs` reader; package `srif-earth`, library `srif`, binary `srif_earth`; `"core_earth"` added to the
`members` line of `srif/Cargo.toml`, nothing else in the workspace touched). Every edit is an exact text replacement
held in `out/jobs/er_patch1.py` (nav.rs, calx.rs), `er_patch2.py` (io.rs), `er_patch3.py` (unit tests);
`out/jobs/er_core_earth.diff` is `diff -ru core/src core_earth/src` (445 lines). Build: `out/jobs/er_build.sh v1`
(= `TARGET=earth JOBS=2 srif/build.sh build --release -p srif-earth --features srif-earth/vrs`, 50 s; frozen as
`out/jobs/er_bin/v1`, the binary of every run here); tests `out/jobs/er_build.sh test`.

| switch (default: off) | what it does |
|---|---|
| `EARTHLAT=<deg>` | latitude (north positive). Switches the model on with the vertical component: `7.292115e-5 sin(lat)` rad/s about world z |
| `EARTHNORTH=<deg>` | direction of true north in the estimator's world, from world x towards world y (counter-clockwise seen from above); adds the horizontal component `7.292115e-5 cos(lat)` along it |
| `EARTHV=0`, `EARTHH=0` | leave the vertical / the horizontal component out of the gyroscope model |
| `EARTHCOR=<c>` | Coriolis acceleration `-2 c w_E x v` (1: on). `w_E` is the full vector when `EARTHNORTH` is given, the vertical part otherwise, whatever `EARTHV` / `EARTHH` say |
| `EARTHSCALE=<s>` | factor on the vector of the gyroscope model (default 1) |
| `EARTHFLIP=1` | the sign of the Earth's rate reversed in both terms (control: the estimator then sees two Earth rates) |
| `EARTHW="x,y,z"` | a rate in the world frame (rad/s) added to the vector of the gyroscope model as it is; works without `EARTHLAT` (used to remove a synthetic rate) |
| `EARTHJAC=1` | the derivatives of the two terms by the attitude and the velocity in the transition (no measurable effect: section 6.4) |
| `GINJW="x,y,z"` + `GINJATT=<file>` | experiment: a rate constant in the world of the reference attitudes of the file (lines `t[s] qw qx qy qz`, body to world; slerp) added to the gyroscope samples of the tracks file when it is read. The tracks file is not changed; not applied to `IMURAW` samples |
| `GINJB="x,y,z"` | experiment: a rate constant in the body added to the gyroscope samples |

A line `EARTH: ...` (the two vectors in the world) resp. `GINJ: ...` is printed to the log when a switch is on.

| file | change |
|---|---|
| `src/nav.rs` | `Inertial` gets `earth_on`, `earth_w` (vector of the gyroscope model), `earth_c` (vector of the Coriolis term), `earth_jac`; constant `EARTH_RATE`; `earth_vec(lat, north)` -> (horizontal, vertical) parts in a world with z up; `earth_f(F, R' w_E, c, dt)` adds the derivatives to a one-sample transition. `predict` and `transition`: per sample `w = w_meas - bg - R' earth_w` (R of the start of the step) and `aw = R_mid a + grav - 2 earth_c x v` (v of the start of the step), both behind `if g.earth_on` so that the default path computes what it did; with `earth_jac` `transition` takes the general product `F Phi` instead of `mul_f_rows` (which assumes an identity velocity block). Tests `earth_terms_against_inertial_space`, `earth_transition_is_the_derivative_of_predict` |
| `src/calx.rs` | `transition_cal` (the factor with inertial calibration states): the same two lines per sample; with `earth_jac` the general product for the sensitivity rows instead of `mul_f_rows20` |
| `src/io.rs` | `load`: `gyro_inject(&mut d, &stamp)` after the tracks file is read, `earth_setup(g)` next to `BAW` / `BGW`; new `env_v3`, `earth_setup` (the `EARTH*` switches), `gyro_inject` (the `GINJ*` switches) |
| `Cargo.toml`, `README.md` | package and binary name; a section on the switches at the end of the README |

Not changed, on purpose: `make_pre` / `make_link` / `back_link` (the lifted links take their deltas from the states),
`start::back_fill` (backwards integration of at most a few seconds before a later first frame), the tracker (it uses
no rate model), `srif/models`.

**To port into `srif/core`**: the three files above; `GINJ*` and `EARTHW` / `EARTHSCALE` / `EARTHFLIP` are experiment
switches and can stay out. For the recommendation of section 9 only the vertical component is needed: `EARTHLAT`
alone.

## 11. What I could not determine

- **What the common baseline is.** Excluded for our filter: the Earth's rotation in the gyroscope
  (three measurements, section 6), any other world-fixed rate in the gyroscope and an attitude-dependent bias
  (section 7.2), a rotation carried by the reference (7.1). Not examined: the images. In particular I did not test
  whether part of the baseline is the row-delay removal overshooting (the steady-rate study itself found that the
  heading wants less of the row-delay model than was applied).
- **What makes the night rate in the head-down, slow phases** (much larger than what the Earth gives there): a
  gyroscope-side term fitted for those phases alone, or the images (section 7.3).
- **The magnetic declination and inclination at the site** were taken from memory (3-4 deg east, 63-64 deg); a web
  search did not return the current model values. The magnetometer check does not depend on them beyond 1-2 deg, and
  the fit with the filter's attitudes agrees with the assumed declination.
- **A small gyroscope g-sensitivity** cannot be excluded on a single recording (section 7.2); only its mean effect
  about the vertical is bounded.
- **The pass share in other conditions.** It was measured on three recordings (one sunlit, one night, one of
  glasses B), ten minutes each, on fixed observations, and once with the front end in the loop (section 5.6). The
  dependence on the age of the points is from nine terciles; I did not vary the front end (number of points,
  probation, photometric share) to move the age on purpose.
- **Glasses on the southern hemisphere or at another latitude**: nothing here tests the latitude dependence; the
  sign and the vector rest on the unit test (physics) and on the fit of section 3 (one site).
- **R_13_15cp, sequence_3_18, sequence_1_20, R_11, R_12 with the front end in the loop**: the live full-length runs
  with the Earth model were made on six recordings only (the machine ran at load 25-30 for most of the time).
  sequence_3_18, sequence_1_20 and R_12 are covered by the rate test's clips (with images and on fixed
  observations) and by the start test; R_11 and R_13 by the start test only.
- **Second rounding samples of the live Earth runs** were made on one recording only (sequence_2_12): the effect is measured on fixed observations,
  where runs are exactly reproducible, and the live runs are compared with the three stored rounding samples of
  the baseline where they exist.

## 12. Files

- Report: `report/earth_rotation.md` (assembled from `out/jobs/er_rep_*.md` by `er_rep_build.sh`; the tables were
  filled in by `er_rep_fill*.py`), status `out/jobs/er_status.txt`.
- Crate: `srif/core_earth`; patches `er_patch1.py` .. `er_patch3.py`, diff `er_core_earth.diff`, build `er_build.sh`
  (logs `er_build_*.log`), binary `er_bin/v1`; checks `er_bit.sh` / `er_bit.out`, `er_imucmp.sh` / `er_imucmp.out`.
- Geometry: `er_geo1.py` (+ `er_geo1_lib.py`; `er_geo1.out`, `er_geo.json`), `er_north.py` -> `er_north.txt` (latitude
  and north per recording, read by `er_run.sh` and `er_wrap.sh`), `er_gps.py` / `er_gps_all.sh` -> `er_gps/` (GPS
  fixes and magnetometer samples of the `.vrs`), `er_geo2.py` (`er_geo2.out`), `er_geo3.py` (`er_geo3.out`: north
  without ground truth), `er_posrate.py` (`er_posrate.out`).
- The Earth's rate in the samples: `er_gc.py` (`er_gc.out`, `er_gc_est.out`, `er_gc_est_prefix.out`, `er_gsens.out`;
  per-recording results `er_gc_*.json`, `er_gc20/`, `er_gc40/`), `er_gc_all.sh`, `er_gc_sum.py`.
- Runs: `er_run.sh` (one run; `CFG=cal`, `EARTH=v|f|fc|flip|c|h`, `OBS=`, `KEEPOBS=1`), `er_batch.sh`, `er_wrap.sh`
  (binary wrapper for the turn and rate tests), queues `er_master*.sh`, `er_q*.sh`, `er_guard.sh`,
  `er_killruns.sh`, `er_wait.sh`; job lists `er_a.list`, `er_t.list` (first plan), `er_t2.list`, `er_c5.list`,
  `er_t3.list` (second plan; generators `er_mkt.py`, `er_mkc.py`, `er_mkq.py`), their `.log` files, `er_q.log`,
  `er_rate.log`, `er_guard.log`, `er_score.log`. Outputs `out/srif/<seq>_ER*.{txt,log,sum,rpe,score}`: `ERn`
  baseline (`er_copyn.sh`, `er_copyn.out`), `ERfc` live with the model, `ERT*` transfer replays, `ERTF*` full-length
  replays of the Earth model, `ERP*` replays on the log of the live `ERfcV` of sequence_4_10, `ERL*` live transfer
  runs, `ERfcV` / `ERnV` sequence_4_10 with the start alignment, `ERv` (sequence_3_17) and `ERfc2` (sequence_2_12,
  `ROWCHUNKS=0`) single live runs; the run `sequence_4_10_ERfc` is the lost start, kept as it is; rate-test and
  turn-test runs under the tools' own names (`<seq>_SRER*_c<id>.*`, `<seq>_YWER*_c<id>.*`, tables
  `out/jobs/sr_tt_ER*.txt`, `yw_tt_ER*.txt`).
- Reference attitudes of the injection: `er_mkatt.py` -> `er_att/<seq>.txt`.
- Start tests: `er_start.sh`, `er_start2.sh`, `er_start3.sh` (`er_start.out`, `er_start3.out`); refused steps of
  runs `er_rej.sh`; gyroscope-weight rate tests `er_ng.sh`.
- Evaluation: `er_tgain.py` (`er_tgain.out`, `er_tgain.json`), `er_tmech.py` (`er_tmech.out`, `er_tmech_var.out`),
  `er_tracks.sh` / `er_tracks.py` (`er_tracks.out`), `er_lag.py` (`er_lag.out`), `er_pair.py` (`er_pair_*.out`),
  `er_win.py` (`er_win_*.out`, `.json`), `er_rest.py` (`er_rest.out`).
- Deleted at the end: the observation logs (`out/srif/*_ERn.obs`, `*_ERfc.obs`, `*_SRERorm65_c*.obs`, 1.7 GB) and
  the per-point tables `er_tracks_<seq>.txt`; the scripts above write them again.

