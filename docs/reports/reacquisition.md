# Point re-acquisition from historical keyrigs (2026-11-25)

Work of the `hk_` agent. Code: `srif/core_hist` (copy of `srif/core`, binary `srif_hist`, everything behind `HIST=1`;
frozen binaries `out/jobs/hk_bin/v0..v8`; the results are of v7). Scripts, lists and logs: `out/jobs/hk_*`; status `out/jobs/hk_status.txt`.
Every statement is marked **[measured]** (a run or a count, with where it is), **[derived]** (follows from the model,
not run) or **[reading]** (my interpretation; could be wrong).

## 1. Conclusions

1. **Full turns made in place are common in these recordings** (the wearers turn on the spot at the control
   points); after such a turn the scene of its start is seen again.
2. **The current default turns too far in full turns**: the turn test gives +0.12 deg per turn on glasses A
   [measured, 6.2].
3. **Seeing the points of the start of a turn again changes the scale about the vertical, and the accuracy with
   it.** With the points re-observed from the keyrig that saw them (`HIST=1`): turn test 0.184 -> 0.085 / 0.070
   deg (two rounding samples; 15 of 28 clips better by more than 0.05 deg, one worse by 0.05); official score of the four
   training recordings run at full length 94.5 -> 96.7 (sequence_1_19), 58.3 -> 62.6 (1_20), 71.7 -> 82.4 (3_17),
   60.7 -> 82.0 (3_18). The scale state about the vertical moves by -0.1 to -0.5e-3 **in every recording** run.
   [measured, 6.5] In the simulation the filter without re-acquisition gives a visual
   error (2e-3 of focal length) to the gyroscope scale (+0.32e-3 at 4 formal sigmas, +1.9e-3 when the focal is not
   a state), and with re-acquisition the scale is right to 0.02e-3. [measured, 5]
4. **The design's premise that the points must stay in the keyrig that saw them, and that a transfer to a recent
   keyframe calibrates the scale wrongly, is not confirmed**, neither in the simulation nor on data. The mechanism
   the filter already had (`REACQ=2`, off by default: a lost point keeps its block for `GAPMAX` frames, changes
   host as the window moves, and is found again by the same alignment) gives the same turn test (0.074), the same
   change of the rate test, and the same full-length gains (sequence_1_19 97.6, 3_17 80.2). The reason is in 3.1: the block of such a point keeps its correlation with every dense variable,
   the gyroscope matrix among them. What the claim does describe is a point created again on a recent keyframe
   (no constraint across the turn) or a kept point with its couplings cut (my first form: over-confident by a
   factor of 40 in position sigma). `REACQ=2` had been set aside after a test on three easy recordings without
   turns (`report/frontend.md`); it had never been run on the turn test. [measured]
5. **The keyrig is neither the more accurate form nor clearly the cheaper one.** It costs 6 dense columns per
   keyrig (K 71 -> 106 on average, at most 146) and +22 % of time per frame (52.2 -> 63.5 ms, three clips run side
   by side); `REACQ=2` leaves K alone and carries more points (1.6 times on the clips, 2.7 times at full length):
   +15 % on the same clips (60.1 ms), and 70-80 ms per frame in its two full-length runs where the keyrigs took
   61-68 (not the same hour). What the keyrig has is a cost bounded by the number of keyrigs whatever the scene,
   and kept points that no approximate elimination touches. [measured; the last sentence derived]
6. **What changes the turns is the re-acquisition after seconds, as the design says.** With the keyrigs' points
   taken again only after 3 s out of view (`HISTGAPMIN=30`) the turn test is the same (0.084) with half as many
   re-acquisitions. Whether the
   re-acquisitions after less than 3 s add accuracy is not resolved: without them the score is 3 points lower on
   both recordings tried (96.7 -> 93.7, 82.4 -> 79.3), and the keyrigs' own two rounding samples differ by up to
   3.8 points (sequence_3_18: 82.0 and 85.8). [measured]
7. **Side effect on plain walking**: on the rate test the sunlit clips move by -0.13 deg/min (from +0.19 to
   +0.06; night -0.1) with every form of re-acquisition, and the keyrigs without the 3 s limit disturb one clip by
   1.4 deg. With the limit the disturbed clip is gone. Whether the shift is a gain is not determined: it is towards
   zero against the pseudo ground truth. [measured; 6.4]
8. **The spread of the gyroscope scale between recordings of one pair of glasses, which was to be the measure of
   consistency of this work, is a thermal law, not an estimation error**: -0.20e-3 / K (glasses B, 15 recordings, 22-41 deg C) and +0.17e-3 / K
   (glasses A), with 0.3-0.4e-3 left about the line; the scale states follow the warm-up inside a recording.
   [measured, 6.3]
9. **Recommendation** (section 8): `HIST=1 HISTGATE=20` is a candidate for the default, to be decided on the full
   sets, with and without `HISTGAPMIN=30`; `REACQ=2` is the alternative that needs no new code. Not done: the
   keyframe made on entering an empty direction cell (not needed for these gains), the sets, the points of the
   corner tracks.

## 3. Design

### 3.1 What a re-observation from a historical keyrig constrains [derived]

States: frames `x_k = (p, R, v, b_a, b_g)`, gyroscope model `w = (I + Dg) w_in - b_g`, camera calibration. Let H be
a keyrig whose pose stays a dense variable after its frame leaves the window, and q a point held in H's body frame.
A later observation of q from frame j is a factor on (pose of j, pose of H, q, camera calibration): with q known
from H's own pixels, N such points measure the relative pose of j and H with the accuracy of the pixels at both ends
(rotation: about 1.5 mrad / sqrt(N) per axis).

The dense block holds, to first order, the chain of inertial factors from H to j. Its rotation part says

    theta_j - theta_H (world) = integral of R(t) [ (I + Dg) w_in(t) - b_g(t) ] dt + gyroscope noise,

so the sensitivity of the predicted relative rotation to an error dDg is `integral R dDg w_in dt`. For a turn about
the body axis u (the vertical in the body frame, `R u = e_z`), `w_in = u psi'`:

    integral R dDg u dpsi = e_z (u' dDg u) (net angle) + integral R (dDg u)_perp dpsi.

- The first term is along the vertical and is **the signed net angle times the scale about the vertical**
  `s_u = u' dDg u`: 2 pi per full turn, zero for a turn there and back.
- The second term is horizontal: the part of `dDg u` orthogonal to u (a misalignment) turns with the body and
  integrates to the chord of the turn: zero over a full turn, largest (2 x) for a half turn.
- The bias enters as `integral R db_g dt`: its vertical part is `T db_u` for a turn that takes T seconds.

So one full turn in place, closed by re-observation, gives one equation `2 pi n s_u - T db_u = closure +- sigma`,
with `sigma^2 = sigma_g^2 T + sigma_vis^2`. Numbers: gyroscope noise 2e-4 rad/s/sqrt(Hz) over 8 s = 0.57 mrad;
visual closure with 40 points 0.25 mrad; so **sigma(s_u) about 1e-4 per turn**, against a prior of 1e-3, a thermal
change of about 1e-3 and the present spread of several 1e-3. What is and is not fixed:
- `s_u` and `db_u` are separated by turns of different sign or duration (`+2 pi s - T b`, `-2 pi s - T' b`), and by
  everything else that fixes the bias (standing, vision between turns);
- other quadratic forms `u' Dg u` need turns made with the head tilted (another u); full turns say nothing of the
  misalignment terms, half turns do;
- the antisymmetric part of Dg is a rotation of the gyroscope axes against the cameras and is (nearly) the same
  thing as the rotation of the camera pair in the body: in the simulation the correlation of `r0.2`, `r1.2` with
  `g10` is 0.98 [measured]. This is why the kept points must keep their camera-calibration columns (section 4);
- the global yaw stays unobservable; nothing here touches it.

**Against re-hosting.** A point that the filter keeps while it is out of view (block `[R | C | d]`, host changed
whenever its host leaves) is the same Gaussian written in other coordinates: `C` holds its correlation with every
dense variable, among them the gyroscope matrix through the inertial rows that were eliminated on the way. A
re-observation then corrects the gyroscope scale by the same amount, to first order. The transfer to a recent
keyrig does not by itself "move the constraint to a recent portion of the trajectory"; it would if the point's
prior were dropped (a new point) or if `C` were cut. What differs in practice:
1. *linearization*: every change of host freezes the product (inverse distance) x (displacement between the hosts)
   at the estimates of that moment (BRACKET.md); a keyrig's point never changes host;
2. *approximate eliminations*: a point with a block is touched by every elimination of a scalar it is coupled to
   (weighted copies, `POL=0`) and by every compression of the latents; a keyrig's point has columns on its own
   parameters and on the camera calibration only, so nothing ever touches it;
3. *cost*: re-hosting must carry every lost point (thousands per minute on real data) through every change of
   keyframe for as long as it may come back; a keyrig carries 6 columns and at most `HISTPMAX` points;
4. *association*: both need the front end to recognise the point.
In the simulation, where 1 and 2 are mild and 3 does not count, the two are equal (section 5).

**Linearization over a turn made with a wrong scale.** The simulation without the focal state has a heading error
of 12 mrad (0.7 deg) per turn before the closure acts, and both forms converge [measured]; second-order terms of a
1-2 deg correction are 3e-4 to 1e-3 rad of the correction itself [derived]. Nothing in the chain is relinearized.
One place needed care: a kept point is linearized at the keyrig's own stereo triangulation, whose inverse distance
is poor (17-29 % on average); its linearization point is moved to the current estimate when its first new
observation becomes rows (`HISTRELIN=1`; exact, because its rows are on the point alone). The effect was not
measurable in the simulation (section 5).

### 3.2 Which keyrigs to keep: coverage of the viewing directions (implemented)

- **Cell**: the yaw of the mean optical axis of the two cameras in `HISTCELL` degrees (default 45; `HISTPITCH`
  adds pitch bands, off by default) at a place of radius `HISTRAD` (2 m). **One keyrig per cell**: a keyframe that
  leaves the window becomes a keyrig when it hosts at least `HISTMINP` (8) kept points and no keyrig of its cell
  stands; the older keyrig stays because it spans more of the trajectory.
- **Its points**: the points lost while it hosted them that the front end can find again (a template is kept),
  good enough (bearing sigma below `HISTSIGB` 10 mrad), at most `HISTPMAX` (60), the best by the determinant of
  their rows.
- **Thinning**: removed after `HISTAGE` (120 s), beyond `HISTFAR` (10 m) from the wearer, or when no point is left;
  above `HISTN` (8) keyrigs the most redundant one goes (of the closest pair in position / 2 m + direction / cell,
  the one with fewer points). A keyrig whose points are being observed is never removed.
- **Cost**: 6 dense columns per keyrig (48 for 8: K goes from about 105 to 150 in the simulation); a kept point is
  3 rows that no elimination, no latent compression and no change of host touches. Time per frame: section 6.
- **Not done**: making a keyframe because the view enters an empty cell. Keyframes are made at least every second
  (`KFGAP=10`) and whenever 30 % of the points have changed, which in a turn of 45 deg/s is every 25-45 deg; the
  keyframe rule was left alone. Thinning "sparser with age" is by redundancy and age limit, not a schedule.

### 3.3 Front end (implemented on the existing template tracker)

A photometric point has a template from the frame that created it. With `HIST` the template of a lost point stays
as long as the estimator keeps the point. A point hosted in a keyrig is looked for when the estimator's prediction
puts it inside an image and it is seen from within 35 deg (`REANG`) and a factor 2 in distance of where the template
was taken: plain alignment of the template from the predicted place in either camera (the `REACQ=2` path that
existed), with a wider limit on the distance from the prediction (`HISTMAXD` 12 px against 8) and the same
correlation threshold. **Consensus**: the offsets (aligned - predicted) of the points found in a frame must agree: at
least `HISTNMIN` (5) points, each within `HISTCONS` (3 px) of the median offset; otherwise none is taken. A point
found again is tracked as any point (same identifier, hosted in the keyrig) while it is in view; its observations
are exempt from the residual gate for `HISTGATE` frames (20 on real data; a turn made with a wrong scale shows as a
residual of many sigmas, which is the information). The exposure and the parasitic-light row time of the new
observation are handled as for any observation; the keyrig's own observation carries the shifts it had.

### 3.4 Alternatives

- **A relative-rotation ("yaw closure") factor** between H and the current frame from the points found again,
  without keeping the points: one would solve the relative pose of the two rigs from the matches and add it as a
  factor. It uses the same information as the point factors when the points have no prior depth, discards the
  translation coupling (the rig returns 0.3-0.6 m away, so the depths matter), and needs its own covariance model.
  Cheaper (no point states) and worth it if the point blocks turn out to cost time; not implemented.
- **Keeping only the keyrig's orientation**: 3 columns instead of 6. The re-observation of near points then has no
  origin to refer to; it works only with the yaw-closure factor above.
- **A map of landmarks in a place frame**: points in a frame fixed to the place, the place frame a state. The same
  as one keyrig with many points; it loses the coverage rule (one frame per direction) and makes all the points of
  a place share one anchoring error. The first form of this work was, unintentionally, a map in the world frame, and
  is over-confident (section 4).
- **Consider (Schmidt) states** for the keyrig poses and their points: the map part is not updated but its
  correlations with the active states are kept, which makes the cost linear in the size of the map. This is the
  nearest published design: Geneva, Maley, Huang, "An Efficient Schmidt-EKF for 3D Visual-Inertial SLAM" (CVPR
  2019, arXiv 1903.08636), which also finds its matches by 2D-to-2D matching against keyframes. In a square-root
  information filter a keyrig pose as a plain dense variable costs 6 columns and is exact, so nothing is gained by
  freezing 8 of them; it would matter with hundreds.
- **What the literature says of the observability**: Yang, Geneva, Zuo, Huang, "Online IMU Intrinsic Calibration:
  Is It Necessary?" (RSS 2020) and its journal version (arXiv 2201.09170): the inertial intrinsics are observable
  under fully excited motion and there is a list of primitive degenerate motions, rotation about one axis among
  the constrained ones. A wearer who turns about the vertical only is such a case: the turns fix one quadratic
  form of Dg (3.1), not the matrix.
  [reading: titles and abstracts looked up on 2026-11-25; the full texts were not read for this work]

## 4. Implementation (`srif/core_hist`)

New files `src/hist.rs` (the keyrigs) and `src/histsim.rs` (the simulation); hooks in the copied files are listed in
`srif/core_hist/README.md` and applied by `out/jobs/hk_patch1.py .. hk_patch12.py` (each replacement must match
once, so they document the merge). With the switches off the binary is `build/srif_u5`: 300 frames of R_01_easy,
default profile and `PROFILE=none`, trajectory, observation log and log lines identical (v0, v1, v7, v8:
`out/jobs/hk_bit.txt`). [measured] The results of section 6 are of binary v7; the source is v8 (v7 + `HISTPLS`,
which changes nothing measurable: 6.4). Unit tests (`hist::tests`): the Jacobians of an observation of a keyrig's point
on the point, the observer, the keyrig's pose and the camera rotation against central differences (2e-7), and the
rows of an anchored point against the observations they are made from. [measured: 2 passed]

How a kept point is held was the delicate part. Three forms, all measured in the simulation (seed 1 or seeds 1-2,
no systematic error; NEES of position / attitude, 3 if consistent; baseline 1.9 / 3.0):

| form | NEES position / attitude | what goes wrong |
|---|---|---|
| rows cut from every dense column but the host's pose (`HISTANCH=0`, v1) | 5400 / 3350 | the point's world direction was tied to all the frames that saw it; taken as known, the point is a landmark fixed in the world with only its triangulation error |
| rows on the point alone with its marginal covariance in the keyrig's frame (`HISTANCH=2`, v2) | 350 / 3.7 | the point's errors are correlated with the relative poses that its re-observation then measures (worst after it has been observed again) |
| from the keyrig's own observations, rows on the point alone (v3, v4; `HISTCALC=0`) | 3.7 / 19 | the bearing is frozen with the camera rotation of that moment; that estimate moves along a direction nearly degenerate with the gyroscope misalignment, and the keyrigs then pull the tilt (0.78 mrad against 0.47) |
| **the same with the columns on the camera rotations, positions and intrinsics (`HISTANCH=1`, v5+)** | **1.2 / 1.3** | - |

The form kept: when a new keyframe is made, the kept points hosted in the old one are rebuilt from the old
keyframe's own observations of them (stored when it was made a keyframe): the stereo pair gives bearing and inverse
distance; a point seen by one camera gets its bearing from the observation and its inverse distance from the
estimate with a relative sigma of 20 % (`HISTRHOSD`; this value is from data the filter used: a weak, correlated
prior, flagged). The rows are on the point and the camera calibration only. When the old keyframe leaves, its pose
columns move behind the calibration (a permutation), its velocity and biases are eliminated, and the points stay
hosted in it. A point observed again is an ordinary point with rows; it is not re-anchored.

## 5. Simulation (`srif_hist spin`, `out/jobs/hk_spin.sh`)

A stereo rig (baseline 0.14 m, half angle 1.2 rad, 0.4 px noise at a focal length of 300 px) that stands, walks
and turns 360 deg in 8 s in place four times in 90 s (`SPIN`), in a field of 1500 points, about 190 in view;
IMU noise 2e-4 rad/s/sqrt(Hz), bias walks of the Aria settings; the gyroscope scale about the vertical is wrong by
3e-3; prior on the scales 1e-3; the estimator settings of `srif/run.sh`. `SPINID` decides what a point that comes
back looks like: a new point (no re-acquisition), the same identifier with its block kept and re-hosted (the
existing mechanism), or the same identifier removed when lost unless `HIST` keeps it. Six seeds; scale error in
1e-3, heading error across a turn in mrad. Lists `out/jobs/hk_spin_m1.list`, `hk_spin_m2.list`; table
`python3 -I out/jobs/hk_spinsum.py <list>`. [all measured]

| visual error, states | variant | scale error at the end: mean / rms (formal sd) | heading per turn (rms) | NEES pos. / att. |
|---|---|---|---|---|
| none | no re-acquisition | +0.004 / 0.021 (0.072) | 0.25 | 1.9 / 2.9 |
| | re-hosted | -0.009 / 0.025 (0.068) | 0.11 | 2.4 / 2.4 |
| | historical keyrig | -0.012 / 0.026 (0.069) | 0.14 | 2.0 / 2.7 |
| focal +2e-3, focal not a state | no re-acquisition | **+1.938 / 1.938 (0.072)** | 12.2 | 172 / 2125 |
| | re-hosted | -0.102 / 0.103 (0.068) | 0.33 | 121 / 36 |
| | historical keyrig | +0.270 / 0.333 (0.069) | 3.2 | 176 / 288 |
| focal +2e-3, focal a state (0.5 px) | no re-acquisition | **+0.322 / 0.362 (0.088)** | 1.63 | 7.5 / 14.8 |
| | re-hosted | -0.010 / 0.026 (0.068) | 0.13 | 11.5 / 2.8 |
| | historical keyrig | -0.007 / 0.024 (0.069) | 0.18 | 5.4 / 3.0 |
| the same, 30 % of the returns recognized | re-hosted | -0.008 / 0.027 (0.068) | 0.16 | 6.5 / 3.0 |
| | historical keyrig | -0.015 / 0.025 (0.070) | 0.24 | 2.9 / 3.4 |
| the same, walk around a square (90 deg turns) | no re-acquisition | +0.690 / 0.692 (0.107) | 1.5 | 33 / 112 |
| | historical keyrig | +0.098 / 0.117 (0.097) | 0.34 | 7.3 / 7.2 |
| the same, half turn and back | no re-acquisition | +1.346 / 1.348 (0.100) | 2.8 | 11 / 16 |
| | re-hosted | +0.237 / 0.262 (0.090) | 0.31 | 26 / 6.5 |
| | historical keyrig | +0.607 / 0.623 (0.095) | 1.06 | 27 / 11 |

![simulation](reacq/sim_scale.png)

- (i) Without re-acquisition and without a systematic visual error the scale state converges by itself (the turn
  is measured by the continuous tracking); with a focal error it takes the visual error: +1.94e-3 for 2e-3 of focal
  when the focal is not a state (the filter reports 0.07e-3), +0.32e-3 when it is. This is the mechanism proposed
  for the inconsistent scales of the real filter: any visual error proportional to the rotation goes into Dg.
  [measured; that the real spread has this cause is a reading]
- (ii) With the keyrigs the scale goes to the truth when the focal is a state, with a credible sigma (0.024 rms
  against 0.069 formal), and the heading error per turn drops from 1.6 to 0.18 mrad. When the focal is not a state
  the model cannot explain the data and the result is a compromise (0.33e-3).
- (iii) The re-hosted points do the same, a little better. The premise is refuted for this form.
- A half turn and back has no net rotation, and the improvement there (1.35 to 0.6 / 0.24) cannot come from the
  term of 3.1. I have not established where it comes from (the keyrigs made during the turn are seen again at
  intermediate angles; the focal state may be what gains). [not understood]
- Time per frame in the simulation: 30 ms without, 33-35 re-hosted, 39-41 with keyrigs (one thread, loaded
  machine; K 129 against 105).

## 6. Real data

Binary `out/jobs/hk_bin/v7`; "old" = the same binary with `HIST` off (= `build/srif_u5`, the current default);
"new" = `HIST=1 HISTGATE=20`, everything else at the defaults of section 3.

### 6.2 Turn test (28 clips of `tools/turntest.sh`, `out/jobs/st2_tt.sh <tag> aria VIARULE=1`) [measured]

The existing test of turns: 6 turns or more of rotation in 2-3 minutes of walking, start alignment inside the clip,
heading change against the references. The clips were not chosen for turns made in place. Default = the runs of
the current default made for `preintegration.md` (`PRP0`, `PRP0R`), same wrapper and settings.

| configuration (tag) | mean abs. heading-change error (deg) | S / N strata | rms | per signed turn, glasses A | glasses B | scatter after the per-turn fit, A / B |
|---|---|---|---|---|---|---|
| default (PRP0) | 0.184 | 0.186 / 0.176 | 0.253 | +0.120 +- 0.048 | +0.022 +- 0.033 | 0.25 / 0.10 |
| default, 2nd rounding sample (PRP0R) | 0.190 | 0.195 / 0.177 | 0.259 | +0.123 | +0.021 | 0.26 / 0.10 |
| keyrigs, `HIST=1 HISTGATE=20` (HKh) | **0.085** | 0.094 / 0.061 | 0.114 | +0.057 +- 0.021 | +0.009 +- 0.020 | 0.11 / 0.06 |
| keyrigs, 2nd rounding sample (HKhR) | **0.070** | 0.072 / 0.063 | 0.096 | +0.047 +- 0.018 | +0.013 +- 0.014 | 0.09 / 0.04 |
| keyrigs, points taken again only after 3 s: `HISTGAPMIN=30` (HKh30) | **0.084** | 0.089 / 0.070 | 0.112 | +0.054 +- 0.020 | +0.018 +- 0.021 | 0.11 / 0.07 |
| existing mechanism, `REACQ=2`, no keyrigs (HKg; 27 clips) | **0.074** | 0.078 / 0.064 | 0.087 | +0.046 +- 0.015 | -0.005 +- 0.021 | 0.08 / 0.06 |

- The error is halved, towards the uncertainty of the references (median difference between the references on a
  window 0.06 deg). Clip by clip (HKh against PRP0): 15 clips better by more than 0.05
  deg, one worse by 0.05 (sequence_3_18 clip 5, +0.01 -> +0.06), 12 within. The largest gains are the clips with the largest errors: sequence_4_11 (night)
  clip 0 0.49 -> -0.03, clip 3 0.71 -> -0.09, clip 5 0.40 -> 0.24; R_12_10cp clip 5 -0.46 -> -0.10; sequence_2_11
  clip 5 -0.27 -> -0.09; sequence_3_18 clip 2 -0.22 -> -0.02.
- Per clip 39 keyrigs are adopted and 1800 points found again (mean time out of view 1.9 s); with the 3 s limit
  945 points (mean 4.3 s) and the same result: **the re-acquisitions after seconds carry the gain.**
- **The existing mechanism does as well.** `REACQ=2` (lost points kept `GAPMAX` = 300 frames with their block,
  host changed along the window, found again by the plain alignment; nothing of `hist.rs` runs) has the same table.
  One of its clips (sequence_1_19 clip 0) is missing because I stopped the job chain while it ran; it is not a
  divergence.

### 6.3 The spread of the gyroscope scale between recordings is a thermal law [measured]

![scale against temperature](reacq/thermal.png)

(Figure by `out/jobs/hk_figs_v2.py`; the legend names `S1d` "the default before 2026-11-26". "Current default" in
this report means that default.)

This changes the question the work started from. Final Dg of the current default (`S1d`, full length) on the 20
recordings of set 1 against the temperature of the device over the last five minutes (camera-left temperature of
`out/jobs/tc_therm`; the IMU temperature is missing on many recordings), `out/jobs/hk_thermal.py S1d`:

| glasses | component | spread between recordings (sd; range), 1e-3 | fit against temperature, 1e-3 / K | scatter about the line, 1e-3 |
|---|---|---|---|---|
| B (15 recordings, 22-41 deg C) | Dg(0,0) | 1.10; -2.36 .. +1.37 | -0.165 | 0.35 |
| | Dg(1,1) | 0.68; -2.35 .. -0.13 | -0.099 | 0.26 |
| | Dg(2,2) | 1.87; -3.46 .. +2.24 | -0.290 | 0.36 |
| | about the vertical | 1.33; -2.55 .. +1.67 | -0.204 | 0.33 |
| A (5 recordings, 23-40 deg C) | Dg(0,0) | 1.59; -2.42 .. +1.41 | +0.230 | 0.44 |
| | Dg(1,1) | 1.61; -2.10 .. +1.94 | +0.231 | 0.50 |
| | about the vertical | 1.15; -1.67 .. +1.15 | +0.165 | 0.37 |

- The recordings of glasses B with a positive scale (1_11, 1_14, 1_15, 1_17, 1_19, 1_20) are the cold ones (22-31
  deg C at the end; the device was at 5-14 deg C at their start); the others end at 34-41 deg C. The slopes have the
  size of those of `calibration_thermal.md` (0.13-0.25e-3 / K). The same factory calibration file serves all of
  them (same serial, same rectification matrix in `factory_calibration.json`). Glasses A has five recordings and
  one cold one: its slope rests on that one point.
- So the range of -3.5 .. +2.2e-3 is 19 K of temperature, not an error of the estimate. What is not explained by
  temperature is **0.3-0.5e-3**.
- Within a recording the device warms up in its first minutes (camera-left sensor: sequence_3_18 from 20 to
  38 deg C in five minutes, 3_17 from 28 to 40 in two, 1_19 from 6 to 22 in three, 1_2 from 21 to 39) and is
  steady afterwards. **The scale states follow it**: in sequence_1_19 (`HKf`, `out/jobs/hk_scaletime.py`) Dg(2,2)
  is +4.2e-3 after 30 s, +3.0 after 2 min, +2.6 after 5 min and +2.1 at the end, Dg(0,0) +2.0 -> +1.5 -> +1.2,
  while the device goes from 12 to 22 deg C: the size the law between recordings gives (-0.29 and -0.17e-3 / K).
  In sequence_3_17, warm after one minute, the states stay within 0.3e-3 from the second minute on. So the filter
  does track the warm-up; the turns of the first two minutes are integrated with a scale that is still moving by
  1e-3 (0.36 deg per turn). [measured on these two runs; the temperature of the IMU itself is missing on most
  recordings, the camera sensor stands in for it]

![scale states within sequence_1_19](reacq/scale_time_sequence_1_19.png)

### 6.4 Rate test (43 clips of 60 s without net rotation, `tools/ratetest.sh`, paired with `PRP0`) [measured]

The test for side effects on plain walking. Heading-change error per minute against the pseudo ground truth; the
second line of a cell is the difference to the default clip by clip (in brackets the largest of a clip).

| stratum (clips) | default | keyrigs (HKh) | keyrigs, after 3 s only (HKh30) | existing mechanism (HKg) |
|---|---|---|---|---|
| S, sunlit, glasses A (20) | +0.193 +- 0.071 | -0.002 +- 0.111; **-0.195 +- 0.070** [1.39] | +0.056 +- 0.066; **-0.137 +- 0.030** [0.43] | +0.063 +- 0.084; **-0.130 +- 0.042** [0.45] |
| L, the same recordings in the shade (3) | +0.178 +- 0.092 | +0.119; -0.059 +- 0.052 | +0.164; -0.014 +- 0.051 | +0.284; +0.105 +- 0.050 |
| D, R_12_10cp (4) | +0.155 +- 0.167 | +0.146; -0.009 +- 0.031 | +0.128; -0.027 +- 0.049 | +0.170; +0.015 +- 0.024 |
| N, night (8) | +0.068 +- 0.133 | -0.012; -0.080 +- 0.041 | -0.027; -0.095 +- 0.047 | -0.090; -0.158 +- 0.042 |
| B, glasses B (8) | +0.055 +- 0.088 | +0.046; -0.009 +- 0.024 | +0.058; +0.003 +- 0.019 | +0.036; -0.019 +- 0.042 |

- **Every form of re-acquisition moves the heading rate of the sunlit clips by -0.13 deg/min** (4.5 sigma with
  the 3 s limit) and that of the night clips by -0.1; shade, the controlled recording and glasses B do not move.
  The wearer looks around while walking (4-8 turns of absolute rotation per minute in these clips), so scenes are
  seen again after seconds here too.
- **The keyrigs without the 3 s limit disturb one clip**: sequence_3_18 s1 (the wearer moves at up to 3 m/s; 82
  keyrigs adopted in 71 s, 27 left behind) goes from -0.41 to -1.80 deg, and the scatter of the stratum grows
  (0.071 -> 0.111). With the limit the clip is as the default has it and the scatter is 0.066. The re-acquisitions
  after less than 3 s therefore add nothing on the turn test and cost this clip; at full length the score is
  3 points lower without them on the two recordings tried, which is inside the rounding scatter of these runs
  (6.5), so the limit is to be settled on the sets. What goes wrong in
  that clip was not looked at (short re-acquisitions across a large change of distance, with the residual gate
  off for 2 s, is my guess). [the guess is a reading]
- Whether the shift of -0.13 is a gain is **not determined**. All strata end nearer to zero against the pseudo
  ground truth (S +0.19 -> +0.06, N +0.07 -> -0.03), but part of that mean may belong to the reference. The full-length scores of the two sunlit
  recordings below speak for a gain.
- One hypothesis for the sunlit shift was tested and refuted: that the stored observations of a keyframe carry a
  stale parasitic-light shift. Binary v8 (`HISTPLS`, patch 12) evaluates the shift again at the anchoring: it
  changes by 1e-4 px on average. (The existing mechanism, which has no stored observations, shows the same shift.)

### 6.5 Full length [measured]

`srif/run.sh` (the Aria profile is its default) with `BIN=out/jobs/hk_bin/v7 OMP_NUM_THREADS=3` and `HIST=1
HISTGATE=20` (HKf; second rounding sample HKf2 with `ROWCHUNKS=0`), the same with `HISTGAPMIN=30` (HKf30), or
`REACQ=2` (HKg); scored with `srif/score.sh`. Default: the runs `S1d` / `S1d2`, `S3d` / `S3d2` of the set tables
(4 threads, another day: their times do not compare). `out/jobs/hk_fulltab.py`:

| recording | configuration | score | ATE (m) | GPS path error (m) | scale about the vertical (1e-3) | K (mean) | ms / frame |
|---|---|---|---|---|---|---|---|
| 1_19 | default | 94.5 | 0.21 | 4.87 | +1.67 | 89.8 | 38.3 (4 threads) |
| 1_19 | default, 2nd rounding sample | 93.9 | 0.21 | 4.87 | +1.67 | 89.5 | 38.5 (4 threads) |
| 1_19 | keyrigs | 96.7 | 0.20 | 4.87 | +1.42 | 130.0 | 68.2  |
| 1_19 | keyrigs, after 3 s only | 93.7 | 0.23 | 4.87 | +1.42 | 127.6 | 72.1  |
| 1_19 | existing mechanism (`REACQ=2`) | 97.6 | 0.19 | 4.86 | +1.35 | 89.5 | 70.3  |
| 1_20 | default | 58.3 | 1.32 | 4.94 | +1.66 | 89.8 | 38.4 (4 threads) |
| 1_20 | default, 2nd rounding sample | 58.1 | 1.33 | 4.94 | +1.66 | 88.9 | 38.5 (4 threads) |
| 1_20 | keyrigs | 62.6 | 1.06 | 4.91 | +1.52 | 128.9 | 66.7  |
| 1_2 | default | - | - | 5.32 | -0.87 | 88.5 | 40.1 (4 threads) |
| 1_2 | default, 2nd rounding sample | - | - | 5.35 | -0.88 | 89.1 | 40.5 (4 threads) |
| 1_2 | keyrigs | - | - | 5.30 | -0.98 | 129.5 | 67.3  |
| 3_17 | default | 71.7 | 0.89 | 4.43 | +0.81 | 86.7 | 26.2 (4 threads) |
| 3_17 | default, 2nd rounding sample | 72.5 | 0.87 | 4.37 | +0.82 | 86.2 | 34.2 (4 threads) |
| 3_17 | keyrigs | 82.4 | 0.51 | 4.34 | +0.55 | 127.8 | 61.4  |
| 3_17 | keyrigs, 2nd rounding sample | 82.9 | 0.43 | 4.46 | +0.53 | 125.6 | 65.1  |
| 3_17 | keyrigs, after 3 s only | 79.3 | 0.59 | 4.35 | +0.66 | 127.1 | 68.5  |
| 3_17 | existing mechanism (`REACQ=2`) | 80.2 | 0.54 | 4.38 | +0.35 | 85.5 | 79.8  |
| 3_18 | default | 60.7 | 1.60 | 4.21 | +1.14 | 87.6 | 33.9 (4 threads) |
| 3_18 | default, 2nd rounding sample | 60.7 | 1.57 | 4.21 | +1.10 | 87.6 | 33.4 (4 threads) |
| 3_18 | keyrigs | 82.0 | 0.67 | 4.27 | +0.67 | 129.1 | 65.3  |
| 3_18 | keyrigs, 2nd rounding sample | 85.8 | 0.51 | 4.32 | +0.74 | 130.0 | 67.0  |

- **Score** (keyrigs against the default, first samples, training recordings): 94.5 -> 96.7, 58.3 -> 62.6, 71.7 ->
  82.4, 60.7 -> 82.0. Second rounding samples (`ROWCHUNKS=0`) were run on
  the two recordings of set 3: 82.9 (first 82.4) and 85.8 (first 82.0); the default's two samples differ by
  0.0-0.8 points on the four training recordings. So the gains of 10 and 21-25 points on the two set-3 training recordings (sunlit, 25-33 net turns;
  ATE 0.89 -> 0.51 / 0.43 m and 1.60 -> 0.67 / 0.51 m) are far outside the scatter; the gains of 2-4 points on
  the two set-1 training recordings are of the size of the keyrigs' own scatter (up to 3.8) and rest on one sample
  each.
- **GPS path error**: unchanged (4.2-5.3 m everywhere): it is at the floor of the GPS (3-9 m) and does not resolve
  these changes.
- **Scale about the vertical at the end**: lower by 0.1 to 0.5e-3 with every form of re-acquisition.
- **With the 3 s limit** (`HISTGAPMIN=30`; two recordings): 93.7 and 79.3 against 96.7 and 82.4 / 82.9 without
  it.
- **The existing mechanism** (`REACQ=2`; two recordings): 97.6 and 80.2 against the keyrigs' 96.7 and 82.4 / 82.9:
  the same within the scatter.
- Not run (time): the second samples on the three recordings of set 1, the 3 s limit on sequence_3_18.

### 6.6 Cost [measured]

- State: 6 dense columns per keyrig; 6.8 keyrigs alive on average (at most 8), K 73 -> 104 on 32 clips with full turns made in place,
  88 -> 129 in the full-length runs (at most 146); 300 kept points hosted on average.
- Time per frame of the estimator, three of those clips run one after the other with 3 threads on the loaded machine,
  the four configurations in turn (`out/jobs/hk_timing.sh`, `hk_timing.txt`):

  | | ms / frame (solve, slide) | K (mean) | points in the estimator (mean) |
  |---|---|---|---|
  | default | 52.2 (36.2, 15.9) | 71.0 | 1121 |
  | keyrigs | 63.5 (42.3, 21.1) | 106.1 | 1258 |
  | keyrigs, after 3 s only | 62.6 (41.3, 21.2) | 106.1 | 1351 |
  | existing mechanism (`REACQ=2`) | 60.1 (37.9, 22.1) | 66.5 | 1744 |

  An earlier pair (default, keyrigs) on the same clips gave 53.4 and 64.2 ms.
- At full length `REACQ=2` carries 3030 points in the estimator on sequence_3_17 where the default has 1140 and
  the keyrigs 1370 (the clips are too short to fill its 30 s of kept points), and took 70 and 80 ms per frame in
  its two runs, where the keyrigs took 68 and 61-68 (same threads, not the same hour: indicative).

## 7. What is not done, what is not understood

- **A keyframe made because the view enters an empty direction cell** (3.2). The gains above did not need it:
  keyframes come every 25-45 deg of a turn already. Pitch bands were not tried.
- **The full sets.** Five recordings were run at full length; the decision on the default needs set 1 and the
  set 3 subset with two samples (31 recordings of 12-20 minutes each per sample at 3 threads).
- The corner tracks have no template: only the photometric points can be found again.
- The change of exposure between the keyrig and the return is not modelled in the match (the template is
  normalized; nothing was measured).
- Points seen by one camera in the keyrig take the estimator's inverse distance with 20 % (a prior correlated
  with the rest of the filter; flagged, not measured apart).
- `HISTGATE=20` (no residual gate for 2 s after a re-acquisition) was not varied.
- **Not understood**: (a) in the simulation a half turn and back, which has no net rotation, also improves the
  scale (1.35 -> 0.6e-3); (b) what the short re-acquisitions do to sequence_3_18 s1; (c) why re-acquisition moves
  the heading rate of sunlit and night clips and not the others.
- The yaw-closure factor of 3.4; the GPU paths (they refuse `HIST`).

## 8. Recommendation

1. **Decide on the full sets between `HIST=1 HISTGATE=20` (with `HISTGAPMIN` 0 and 30) and `REACQ=2`, against the
   default.** Both forms halve the turn-test error and raise the scores of the training recordings tried by 2 to 21 points;
   the keyrigs cost 22 % of time and 35 dense columns, `REACQ=2` 15 % on short clips and more at full length,
   and no new code. I would run the keyrigs first: the cost is bounded by `HISTN` whatever the scene, and the
   kept points do not pass through the approximate eliminations; but nothing measured here separates the two. The 3 s limit removes the one disturbed rate-test clip and is 3 points lower on the
   two recordings where it was run at full length (inside the rounding scatter): neither is enough to choose. The default should not change before
   the sets are in: five recordings are not the benchmark, and the rate-test shift is unexplained.
2. **The premise "the gyroscope scale is inconsistent between recordings" should be retired**: it is temperature
   (6.3). A thermal model of the gyroscope scale from the device temperature (already parked as "thermal states")
   would take 2-3e-3 out of the first minutes of a cold start.
3. Other uses of historical keyrigs, in the order I would try them: (a) the same machinery with `HISTAGE` of
   minutes for returns to a place (a walk around a block): the columns are there, the front end needs a search
   wider than 12 px; (b) the keyframe on entering an empty cell, for places where the wearer turns fast;
   (c) a yaw-closure factor when the point blocks are too many.
