# UZH-FPV: the estimator on a racing drone

The UZH-FPV drone racing dataset (https://fpv.ifi.uzh.ch; Delmerico et al., ICRA 2019) is flown by a pilot, at 8 to
12 m/s top speed outdoors and 5 to 10 m/s in a hall: a Qualcomm Snapdragon Flight board with a stereo pair of
640 x 480 global-shutter fisheye cameras at 30 Hz (7.9 cm baseline) and an IMU at 500 Hz, the cameras looking forward
or 45 degrees down. This report describes what the estimator needed to run on the dataset, how the result is
measured, and what it is against the dataset's leader board (https://fpv.ifi.uzh.ch/uzh/uzh-fpv-leader-board/):
on the outdoor sequences and on the indoor ones, with one set of settings. Everything was run on 2026-12-01/02
with this folder; the commands are at the end, and the changes file by file, settings and code, are in
[uzhfpv_changes.md](uzhfpv_changes.md). Section 6, of 2026-12-03, is the same result with a preparation of the
tracks that looks at nothing later than the frame at hand. That is the default of the scripts since; the runs of
sections 3 to 5 are those of `CAUSAL=0`.

## 1. Data

`get_uzhfpv.sh <seq>` downloads the Snapdragon recording of a sequence and the Kalibr calibration of its rig
(`outdoor_forward`, `outdoor_45`, `indoor_forward`, `indoor_45`), checks the archive's member list, and converts it
to the layout the tracker and the estimator already read (TUM-VI's `mav0`): images named by the left camera's
stamp, `imu0/data.csv`, the ground truth, `dso/camchain.yaml`, the two Kannala-Brandt lines `kb.txt`, and
`times.txt` (frame, camera stamp as distributed, time on the IMU's clock).

- Image times are put on the IMU's clock: camera stamp + Kalibr's `timeshift_cam_imu` (outdoor -8.0 ms forward rig,
  -8.6 ms 45 degree rig; indoor -16.7 ms and -14.8 ms). With the time offset as a state (`CAL=..td`) the estimator
  finds +0.75 ms on top of that on outdoor_forward_1 (0.553 % against 0.563 %), +1.7 ms on outdoor_45_1 (0.772 %
  against 0.842 %) and +1.3 ms on the indoor 45 degree rig (worse there, section 3): the shift is right to 2 ms,
  and the state is not in the profile.
- A stereo pair is a left image and the right image stamped within 1 ms of it. The two image lists of a recording
  do not always start with the same exposure (indoor_forward_10: one image apart), so pairs are not matched by
  their position in the lists.
- The ground truth (`groundtruth.txt`: the pose of the IMU from a total station fused with the on-board sensors,
  500 Hz) is in the IMU's frame, covers only part of each flight, and carries the camera's stamps, not the IMU's
  (below).
- Sequences with public ground truth: outdoor_forward_1, _3, _5 and outdoor_45_1; indoor_forward_3, _5, _6, _7, _9,
  _10 and indoor_45_2, _4, _9, _12, _13, _14. The leader board's six sequences (indoor_forward_11, _12, indoor_45_3,
  _16, outdoor_forward_9, _10) have none; they can be run, not scored.

Each recording starts at rest, is carried to the start by hand, stands still, takes off, and ends in a rough
landing. `tracks.sh` takes it from the quietest second among the first four (initial attitude and gyroscope bias)
to the landing (the last frame is 1.6 to 3.9 s after it: 0.5 s, and the 1.1 to 3.4 s of the start, because the
tracker counts the length of a run from its first frame), which `tools/uzhfpv_takeoff.awk` finds from the accelerometer (the motors' vibration is 4 to 6 m/s2
rms; its take-off times on outdoor_forward_9 and _10 are the 372 s and 674 s the leader board gives as the start of
its evaluation). The walk to the start is worth having: the biases and the camera rotations settle before the
flight (section 4). `FLIGHT=1` starts at the last second at rest before the take-off instead. The quietest
second, the landing, the stereo self-calibration and the masks of section 3 are all found from the whole recording
before its first frame is tracked; section 6 has the version that does without.

**The clock of the ground truth.** The estimator works on the IMU's clock, and its trajectory was first scored with
those times. The ground truth is not on that clock. The lag at which the norm of the gyroscope's rate fits the
rotation rate of the ground truth's attitude best (correlation 1.00; a negative lag: the ground truth's stamp of
an instant is earlier than the IMU's) is, per sequence, next to the shift Kalibr gives between camera and IMU:

| sequences | lag of the ground truth against the IMU (ms) | `timeshift_cam_imu` (ms) |
|---|---|---|
| indoor_forward_3, _5, _6, _7, _9, _10 | -14.9 -9.1 -14.7 -15.7 -14.5 -8.3 | -16.7 |
| indoor_45_2, _4, _9, _12, _13, _14 | -15.4 -8.5 -12.9 -14.5 -15.1 -16.6 | -14.8 |
| outdoor_forward_1, _3, _5 | -0.4 -6.1 +0.2 | -8.0 |
| outdoor_45_1 | -8.3 | -8.6 |

Eleven of the sixteen are within 3 ms of the camera's clock, three half-way between the two, two outdoor ones on
the IMU's (the ground truth was aligned in time sequence by sequence when it was made). A pose is
therefore reported with the stamp its image has in the dataset, as the leader
board's format has it: `tools/uzhfpv_submit.awk` writes `<out>/<seq>_<tag>.lb.txt` in the leader board's format ("timestamp tx ty
tz qx qy qz qw") with the stamps of `times.txt`, and the measure of section 2 is taken on that file. (It also
restores the stamps' digits: the estimator writes its times with 12 significant digits, which is 10 ms at the
epoch times of indoor_forward_5 to _12.) Scored on the IMU's clock the same trajectories give 0.440 % / 0.0122 deg/m
outdoors instead of 0.425 / 0.0101, and 0.496 / 0.0274 indoors instead of 0.458 / 0.0177: at 5 to 10 m/s, 15 ms are
8 to 15 cm, and at 1 rad/s nearly a degree. `mocap0/data.csv`, which the ATE of `run.sh` reads, is the ground truth
moved onto the IMU's clock with the same shift.

## 2. The measure

The leader board ranks by the relative error of the KITTI kind as `rpg_trajectory_evaluation` computes it: for every
pose a sub-trajectory of 40, 60, 80, 100 and 120 m of ground-truth path; the estimated relative pose against the true
one; the translation error in % of the length and the rotation error in degrees per metre, averaged over all samples
of all lengths (and, for the overall figure, of all sequences). `srif-eval fpv <groundtruth> <trajectory>` computes
it (`eval/src/fpv.rs`; `--xyzw` for a trajectory in the leader board's format; `--pairs` pools several sequences;
`--detail` per length, with the rotation error split into yaw and tilt). A pose is compared with the ground-truth
sample nearest in time, within 20 ms. It was checked against the toolbox's own functions (`compute_relative_error` with
`compute_comparison_indices_length`, commit 8c8ceec) on the same matched poses: same sample count and the same
numbers for every length.

Two properties of this measure matter for what follows. The sub-trajectories are laps of a race track, so start and
end are never more than about 40 m apart whatever the path length: the translation error in metres is nearly the
same for all five lengths, and what it measures is the orientation error at the start (1 degree is 0.5 m at 30 m)
and the local scale, not accumulated drift. And the rotation error of all the best entries is the same 0.012 to
0.018 deg/m (about 1 degree per sub-trajectory), which is what the ground truth's own orientation noise would give:
the bias of the gyroscope that the ground truth's rotation implies jumps by several mrad/s between 6 s windows,
and an estimator with a stiffer gyroscope bias scores better against it, not worse.

## 3. What the dataset needed

**Inertial noise.** The dataset's `imu.yaml` gives 0.1 m/s2/sqrt(Hz) and 0.05 rad/s/sqrt(Hz), about 30 and 250
times the noise of the sensor (an MPU-9250 class device: 3e-3 and 2e-4). Kalibr tolerates such values; an estimator
that weighs the inertial factor against the images by them does not. With them the accelerometer bias and the
rotation between camera and IMU are not separable from the motion: the bias estimate wandered by 1 m/s2, the
camera rotation states drifted 28 mrad from the calibration (8 sigma of their prior), the attitude was 1.7 degrees
off. The profile (`profiles/uzhfpv.env`) scales the densities to the sensor's (`NA=0.03 NG=0.004`), holds the biases
stiffer than the file's random walks (`BAW=2e-4 BGW=1e-5` against 2e-3 and 4e-5), and starts the accelerometer
bias with a prior of 0.03 m/s2 instead of run.sh's 0.1 (the take-off, below).

**Stereo calibration of the forward rig.** The corner tracker found 2 to 8 right-camera matches per frame on the
forward-looking rig (66 on the 45 degree rig, 88 on TUM-VI). The cross-camera matches lie 2 px off their epipolar
lines, the same on all three forward sequences: the second camera is rotated against the first by (6, 3, -2) mrad
from where Kalibr's chain puts it, and the tracker's epipolar gate of 1.5 px refuses nine matches in ten. The
estimator's own calibration states had found the same rotation, (7.0, 2.1, -1.4) mrad on outdoor_forward_1, from
the photometric observations alone. `srif-track klt --xcal <n>` now refines the second camera's rotation before
the tracking: corners of n images spread over the recording are matched across the cameras and the small rotation
that brings them onto their epipolar planes is fitted (Huber). `tracks.sh` uses 200 images; the result is written
into the tracks file's `E1` line, which is where the estimator takes the extrinsics from.

| sequence | rotation found (mrad) | within 1.5 px before | after | right-camera matches per frame before | after |
|---|---|---|---|---|---|
| outdoor_forward_1 | 5.90 2.32 -1.27 | 44 % | 87 % | 4 | 38 |
| outdoor_forward_3 | 6.49 3.80 -1.91 | 27 % | 92 % | 2 | 45 |
| outdoor_forward_5 | 5.06 3.31 -1.77 | 59 % | 86 % | 8 | 42 |
| outdoor_45_1 | 0.89 0.80 -0.76 | 93 % | 93 % | 66 | 66 |

The rotation about the image's vertical axis (the vergence, which sets the depth of a stereo point) is the weakly
determined part of this fit; the estimator's states `r1` take it from there (`CAL=r0t0r1t1`, run.sh's default).

Indoors the same fit shows that the pair's geometry is a property of the day, not of the rig. The forward rig is
within 2 mrad of Kalibr's chain on indoor_forward_3, 6 to 8 mrad off about the second axis on _5 to _11, and on _12
off about the first axis like the outdoor flights; the 45 degree rig moves from (-2, 1, 0) mrad on indoor_45_2 to _4
to (-4 to -6, 4 to 9, 1 to 5) on _9 to _16, where a quarter of the cross-camera matches stay more than 1.5 px from
their epipolar line after the fit and the tracker gets 20 to 30 right-camera matches per frame instead of the
forward rig's 60 to 70:

| sequence | rotation found (mrad) | within 1.5 px before | after | right-camera matches per frame |
|---|---|---|---|---|
| indoor_forward_3 | 1.44 -0.12 -1.72 | 94 % | 94 % | 63 |
| indoor_forward_5 | 0.75 6.10 -1.23 | 94 % | 96 % | 71 |
| indoor_forward_6 | 0.59 6.13 -1.25 | 91 % | 94 % | 61 |
| indoor_forward_7 | 0.61 5.37 -1.76 | 92 % | 94 % | 61 |
| indoor_forward_9 | -0.22 6.57 -1.08 | 91 % | 94 % | 62 |
| indoor_forward_10 | -0.25 7.66 -0.47 | 93 % | 95 % | 63 |
| indoor_forward_11 | 0.10 7.86 -0.92 | 91 % | 94 % | 70 |
| indoor_forward_12 | 6.27 1.76 -1.72 | 41 % | 96 % | 69 |
| indoor_45_2 | -2.07 1.06 0.17 | 83 % | 84 % | 34 |
| indoor_45_3 | -1.82 1.36 0.33 | 86 % | 87 % | 41 |
| indoor_45_4 | -1.58 0.83 0.03 | 87 % | 87 % | 34 |
| indoor_45_9 | -4.40 3.71 0.84 | 66 % | 82 % | 31 |
| indoor_45_12 | -5.57 8.57 4.69 | 54 % | 80 % | 27 |
| indoor_45_13 | -3.99 5.41 2.16 | 70 % | 80 % | 24 |
| indoor_45_14 | -4.06 4.97 1.76 | 64 % | 74 % | 20 |
| indoor_45_16 | -3.82 5.74 2.66 | 69 % | 74 % | 23 |

**The drone in its own images.** The forward rig's left camera sees the frame of the drone across the top of the
image (9.6 % of it), the right one a sliver. A point on the frame, or on its outline against the moving
background, does not move: it looks like a point at infinity straight ahead. `srif-track mask` finds these pixels
without a model of the vehicle: over the images in which the scene has moved, an edge of the vehicle is in the same
place every time, so the gradient of the mean image is as strong there as the mean gradient magnitude, while the
scene's edges average out. Static edge pixels are grown by 10 px, and what they cut off from the middle of the image
is masked with them (`track/src/mask.rs`). The tracker makes no corner there and ends a track that moves onto it
(`--mask`); the photometric front end makes no point there and does not follow one onto it (`PHMASK`). `tracks.sh`
makes the masks, `run.sh` passes them. Indoors less of the vehicle is in view: 1.0 % of the forward rig's left image,
0 to 0.3 % on the 45 degree rig.

**The cameras' principal points.** The calibration files do not describe the cameras of the flights either. With the
settings chosen outdoors the indoor 45 degree rig had nearly twice the rotation error of the indoor forward rig and
three times that of the outdoor flights (0.031, 0.018, 0.011 deg/m), the excess all in yaw and growing in proportion
to the length of the sub-trajectory (1.1 degrees over 40 m, 3.5 over 120 m; tilt 0.5 throughout). On those flights,
which turn at 0.4 to 0.9 rad/s nearly all the time, the estimate turned 0.3 to 0.5 % more than the drone did (1.5 to
4.3 mrad/s; the same number from the rotation that maps 10 s of the estimated path onto the total station's
positions and from the difference to the ground truth's attitude), and its path was 0.7 to 2 % small, as it must be
when the turn rate is too high and the accelerometer fixes the centripetal acceleration. The gyroscope was not the
cause: integrated alone, with the bias it shows at rest, it stays within 1.7 mrad/s of the ground truth on these
flights; the images pulled the attitude, and the estimated gyroscope bias with it (1.5 to 2 mrad/s about the
vertical axis in 30 s, against a walk that allows 0.05). Neither was the second camera: one camera alone turns
nearly as much too far (3.8 against 4.3 mrad/s on indoor_45_14).

The principal points as states find the fault (`CAL=..i0i1 CALINT=2,3`: two states per camera, prior 1 px; the
formal sigma of what is found is 0.02 to 0.03 px):

| indoor_45_ | 2 | 4 | 9 | 12 | 13 | 14 |
|---|---|---|---|---|---|---|
| left camera's principal point found, against Kalibr's (px) | -1.5 -0.4 | -1.2 -0.8 | -1.8 -0.7 | -2.5 -0.5 | -2.3 -0.7 | -2.3 -0.6 |
| right camera's | -1.3 -0.7 | -0.8 -1.0 | -1.3 -1.0 | -1.4 -0.9 | -1.2 -1.0 | -1.3 -1.0 |
| left camera's rotation state about its second axis, before and after (mrad) | 13.1, 8.1 | 12.5, 9.0 | 12.6, 6.2 | 7.9, -0.9 | 7.8, 0.2 | 6.9, -0.1 |
| the estimate's excess turn rate before (mrad/s) | 1.8 | 1.5 | 0.9 | 1.5 | 2.7 | 4.3 |
| after | 0.5 | 0.7 | -0.1 | 0.8 | 1.1 | 1.8 |
| local scale, truth over estimate, before | 1.011 | 1.007 | 1.020 | 1.007 | 1.007 | 1.013 |
| after | 1.006 | 1.004 | 1.016 | 1.003 | 1.003 | 1.013 |
| relative error before | 0.490 % / 0.0251 | 0.577 / 0.0268 | 0.895 / 0.0290 | 0.661 / 0.0307 | 0.505 / 0.0362 | 0.610 / 0.0398 |
| after | 0.310 % / 0.0096 | 0.447 / 0.0160 | 0.551 / 0.0259 | 0.444 / 0.0178 | 0.283 / 0.0151 | 0.350 / 0.0179 |

("After" is the profile, which also has the bias walk of the next paragraph.) Until then the estimator had put the
principal point into the camera's rotation, the only place it had: 7 to 13 mrad about the second axis, of which
3.5 to 9 go once the principal point is a state. A shifted principal point is not a rotation on a fisheye, and what
was left turned the estimate. The flights fall into two groups that agree among themselves (2, 4, 9 and 12, 13, 14).
The outdoor forward rig shows the same kind of offset, the same on its three flights (left camera -1.2 to -1.7 px
in x, right camera -0.9 to -1.1 px in y); what it gains from the states is less (next paragraph but one). On the
indoor forward rig what is found is below 1 px with signs that change from flight to flight, and nothing is gained.

All the intrinsics as states (`CAL=..i0i1`: focal lengths, principal point, four distortion coefficients per camera,
priors 1 px and 1e-3) are a little better than the principal points alone on the 45 degree rigs (outdoor_45_1 and
indoor_45_2, _4, _9, _13, _14 together: 0.384 % / 0.0149 deg/m against 0.402 / 0.0161; 0.596 / 0.0302 before) and the
wrong setting on the forward rigs (outdoor_forward_1, _3, _5 and indoor_forward_3, _7 together: 0.522 / 0.0235
against 0.429 / 0.0139; 0.477 / 0.0140 before). There the focal lengths go up to 1.7 px (0.6 %) short. The likely
reason is the gyroscope: on the indoor forward flights its rate about the vertical, integrated with the bias at
rest, is 0.24 to 0.47 % high against the ground truth (within 0.3 % on the indoor 45 degree flights, which were
flown on other days), and a focal length and a gyroscope scale are the same thing to an estimator that turns: with
the focal length fixed the images hold the scale, with it free the gyroscope's error passes into the yaw. The focal
lengths alone as states do nothing for the 45 degree rig (they move by 1 px whatever their prior, and the yaw error
stays), and the distortion coefficients can act as a focal length too (principal point and distortion without the
focal lengths, indoor_forward_3: 0.0189 deg/m against 0.0123). The profile therefore takes the principal points
only, `CAL=r0t0r1t1i0i1 CALINT=2,3`.

**The accelerometer's vertical bias after the take-off.** At rest before the take-off the accelerometer's z axis
(the vertical one: the board is level on both rigs) reads more than after the landing: 10.21 against 9.81 m/s2 on
indoor_45_9, 9.93 against 9.85 on indoor_45_14, 0.03 to 0.05 m/s2 more on the forward rig. Against the ground truth
(accelerometer minus the specific force that the ground truth's positions and attitude give, means over 6 s) the
bias of that axis falls during the first 10 to 15 s of the flight, from 0.45 to 0.14 m/s2 on indoor_45_9 and from
0.17 to 0.02 on indoor_45_2: the board, warm from standing switched on, presumably cools in the propellers' wash.
The profile's stiff walk (2e-4 m/s2/sqrt(s), which is right for the horizontal axes and for the rest of the flight)
keeps the estimate at the value before the take-off, 0.36 to 0.40 m/s2 on indoor_45_9 to the landing: 2 % of the
specific force, and a path 2 % small. `BAWZ` (new, `core/src/nav.rs`) gives the bias along the sensor's z axis a
walk of its own. With 1e-2, and nothing else changed, the error of indoor_45_9 falls from 0.895 % to 0.635 % and
that of indoor_45_2 from 0.490 % to 0.455 %; indoor_45_13 and _14 do not change (the four together: 0.578 % / 0.0325
deg/m to 0.535 / 0.0335; with the principal points 0.345 / 0.0153); 3e-2 is no different. Where the bias does not
move the looser walk costs a little: the estimate of the bias then follows the manoeuvres by up to 0.1 m/s2, and
indoor_forward_6 goes from 0.693 % to 0.738 %, indoor_forward_10 from 0.418 % to 0.480 %. Outdoors the one flight
that was run both ways gains from each of the two settings, and more from this one: outdoor_forward_5 goes from
0.753 % to 0.608 % with the walk alone, to 0.716 % with the principal points alone, and to 0.485 % with both.
`BAWZ=1e-2` is in the profile; a walk that is loose only in the seconds after the take-off is the model that would
fit, and was not built.

**What was tried and did not help.** On outdoor_forward_1, before the indoor work: the camera time offset as a
state (no change), a looser stereo rotation walk (`CALROTRW`, no change), the dataset's own noise densities
(above), fixed extrinsics (`CAL=`: 5.5 %, the calibration is not good enough for that). One camera alone was better
than the pair as long as the stereo chain was Kalibr's (0.87 % against 1.00 %), the gyroscope's scale and
misalignment matrix as states (`gm`: 1.2 to 1.5 % on the two short sequences against 0.8 to 0.9 %; a fit of that
matrix against the ground truth's rotation rate finds nothing consistent between the sequences either), a looser
gyroscope bias walk (`BGW=2e-4`: 0.65 % against 0.56 %), historical keyrigs (`HIST=1`, no change), 500 photometric
points instead of 350 (0.538 % against 0.550 % over the four sequences, for more time). The intrinsics as states
were worse there at that stage (0.76 % against 0.62 %, before the masks and the bias settings; what they do with
the final settings is above).

On indoor_45_2, _9, _13, _14 (together 0.578 % / 0.0325 deg/m with the outdoor settings), looking for the yaw
error: the focal lengths alone as states (`CALINT=f`: 0.593 % / 0.0325, with a 4 px prior the same), a looser prior
of the camera rotations (`CALROT=15`: 0.579 / 0.0324, the states end where they ended), the time offset (`td`:
+1.3 ms, 0.601 / 0.0366), a looser first accelerometer bias (`BA0=0.1`: 0.576 / 0.0323), the accelerometer's matrix
(`am`: 0.597 / 0.0316; its z scale goes to -1.4 % on indoor_45_9, the bias step again), a gyroscope bias ten times
stiffer (`BGW=1e-6`: 0.559 / 0.0294, a tenth less yaw error and not the cause), one camera (indoor_45_14: 0.610 /
0.0359; on indoor_45_2 the scale was lost at the start). Looser priors of all the intrinsics (4 px, 5e-3: 0.423 /
0.0128 on the four) are no better than the defaults (indoor_45_13: 0.367 % against 0.284 %) and let the second
camera wander (7 px of principal point against 20 mrad of rotation on that sequence). On the indoor forward rig the
principal points alone as states, without the bias walk: indoor_forward_6 0.686 % (0.693 % without), indoor_forward_10
0.596 % (0.418 %). The gyroscope's matrix as states with the final settings, indoor_forward_3: 0.371 % / 0.0237 deg/m
against 0.322 / 0.0123; its scale about the vertical goes to -0.7 %, more than the ground truth shows, and the
estimate then turns 2.3 mrad/s too little where it turned 1.5 too much.

## 4. Results

`eval_uzhfpv.sh all CAUSAL=0`: the sixteen sequences with public ground truth, each from the start of its recording
to the landing, one profile (`uzhfpv`), a causal estimator (but see section 6 for its input, and for the default
without `CAUSAL=0`), no loop closure. "Before" is the profile as it stood after the outdoor work
(the inertial noise, the stiff biases and the bias prior of section 3; Kalibr's principal points, one walk for the
accelerometer bias), scored in the same way; the columns after it are the profile.

| sequence | ground-truth path | samples | before: translation | rotation | profile: translation | rotation | ATE se3 |
|---|---|---|---|---|---|---|---|
| outdoor_forward_1 | 230 m | 4252 | 0.500 % | 0.0113 deg/m | 0.422 % | 0.0115 deg/m | 0.213 m |
| outdoor_forward_3 | 677 m | 9959 | 0.431 % | 0.0088 deg/m | 0.361 % | 0.0072 deg/m | 0.307 m |
| outdoor_forward_5 | 141 m | 1458 | 0.753 % | 0.0125 deg/m | 0.485 % | 0.0123 deg/m | 0.121 m |
| outdoor_45_1 | 131 m | 1644 | 0.781 % | 0.0191 deg/m | 0.767 % | 0.0221 deg/m | 0.226 m |
| indoor_forward_3 | 278 m | 5199 | 0.310 % | 0.0117 deg/m | 0.322 % | 0.0123 deg/m | 0.279 m |
| indoor_forward_5 | 53 m | 404 | 0.565 % | 0.0263 deg/m | 0.639 % | 0.0303 deg/m | 0.164 m |
| indoor_forward_6 | 208 m | 3000 | 0.693 % | 0.0173 deg/m | 0.760 % | 0.0187 deg/m | 0.420 m |
| indoor_forward_7 | 315 m | 6786 | 0.599 % | 0.0254 deg/m | 0.604 % | 0.0266 deg/m | 0.327 m |
| indoor_forward_9 | 124 m | 2251 | 0.495 % | 0.0133 deg/m | 0.481 % | 0.0180 deg/m | 0.190 m |
| indoor_forward_10 | 130 m | 2507 | 0.418 % | 0.0115 deg/m | 0.552 % | 0.0155 deg/m | 0.236 m |
| indoor_45_2 | 208 m | 4554 | 0.490 % | 0.0251 deg/m | 0.310 % | 0.0096 deg/m | 0.178 m |
| indoor_45_4 | 165 m | 3578 | 0.577 % | 0.0268 deg/m | 0.447 % | 0.0160 deg/m | 0.149 m |
| indoor_45_9 | 128 m | 1631 | 0.895 % | 0.0290 deg/m | 0.551 % | 0.0259 deg/m | 0.184 m |
| indoor_45_12 | 109 m | 2371 | 0.661 % | 0.0307 deg/m | 0.444 % | 0.0178 deg/m | 0.123 m |
| indoor_45_13 | 158 m | 3227 | 0.505 % | 0.0362 deg/m | 0.283 % | 0.0151 deg/m | 0.134 m |
| indoor_45_14 | 216 m | 3739 | 0.610 % | 0.0398 deg/m | 0.350 % | 0.0179 deg/m | 0.182 m |
| **outdoor, all four** (mean over the samples) | 1179 m | 17313 | 0.508 % | 0.0107 deg/m | **0.425 %** | **0.0101 deg/m** | |
| **indoor forward, all six** | 1109 m | 20147 | 0.504 % | 0.0176 deg/m | **0.535 %** | **0.0195 deg/m** | |
| **indoor 45, all six** | 982 m | 19100 | 0.588 % | 0.0312 deg/m | **0.376 %** | **0.0158 deg/m** | |
| **indoor, all twelve** | 2091 m | 39247 | 0.545 % | 0.0242 deg/m | **0.458 %** | **0.0177 deg/m** | |
| **all sixteen** | 3270 m | 56560 | 0.534 % | 0.0201 deg/m | **0.448 %** | **0.0154 deg/m** | |

Per length (40, 60, 80, 100, 120 m), profile:

| | translation (%) | rotation per sub-trajectory (deg) | of it yaw | tilt |
|---|---|---|---|---|
| outdoor | 0.646 0.447 0.371 0.319 0.287 | 0.63 0.64 0.66 0.76 0.83 | 0.29 to 0.65 | 0.41 to 0.52 |
| indoor forward | 0.695 0.585 0.507 0.414 0.381 | 1.10 1.24 1.39 1.53 1.50 | 0.70 to 1.15 | 0.63 to 0.73 |
| indoor 45 | 0.480 0.334 0.406 0.287 0.322 | 0.75 0.97 1.25 1.31 1.58 | 0.50 to 1.37 | 0.41 to 0.65 |
| indoor 45 before | 0.705 0.498 0.633 0.514 0.545 | 1.30 1.88 2.50 2.99 3.60 | 1.13 to 3.49 | 0.41 to 0.64 |

The translation error is 0.19 to 0.46 m at every length (section 2).

How outdoor_forward_1 got there (each line adds to the one before; flight only unless said; the lines down to "from
the start of the recording" were scored with the estimator's own stamps, the IMU's clock):

| step | translation | rotation |
|---|---|---|
| as distributed: the dataset's noise file, Kalibr's stereo chain (whole recording) | 1.370 % | 0.0481 deg/m |
| the same, flight only | 3.391 % | 0.0400 deg/m |
| the sensor's noise (`NA=0.03 NG=0.004`) | 0.767 % | 0.0132 deg/m |
| stereo self-calibration (`--xcal`) | 0.624 % | 0.0134 deg/m |
| accelerometer bias walk 5e-4 | 0.576 % | 0.0131 deg/m |
| masks of the drone's frame | 0.563 % | 0.0125 deg/m |
| bias walks 2e-4 and 1e-5 | 0.508 % | 0.0118 deg/m |
| accelerometer bias prior 0.03 m/s2 | 0.492 % | 0.0111 deg/m |
| from the start of the recording | 0.470 % | 0.0110 deg/m |
| the same run with the stamps of the images as distributed (section 1) | 0.500 % | 0.0113 deg/m |
| principal points as states, vertical bias walk | 0.422 % | 0.0115 deg/m |

**What is left.**

- The indoor forward rig gains nothing from the two settings that came from the 45 degree rig and loses a little
  (0.504 % to 0.535 %): its principal points and its vertical bias are right as they are, and two more things to
  estimate are two more ways to be wrong (section 3). Its rotation error is now the largest of the three groups,
  and it is yaw (0.7 to 1.15 degrees per sub-trajectory). The gyroscope's rate about the vertical is 0.24 to 0.47 %
  high against the ground truth on these flights, and the gyroscope's matrix as states overcorrects it (section 3).
- The estimate of the indoor 45 degree rig still turns 0.5 to 1.8 mrad/s too fast and its path is still 0.3 to
  1.6 % small. With all the intrinsics as states the turn rate of indoor_45_13 and _14 is 0.8 and 1.1 mrad/s: the
  cameras of those days are not Kalibr's cameras with another principal point, and the forward rig does not allow
  the setting that would find the rest.
- The take-off. While the drone accelerates away the estimated accelerometer bias is off for some seconds (by 0.1
  to 0.15 m/s2 outdoors with the earlier settings; the vertical one above), and the path of those seconds comes out
  2 to 5 % wrong. On a flight of 50 to 140 m most sub-trajectories contain the take-off, on outdoor_forward_3 few
  do. Starting at the beginning of the recording instead of at the take-off helps (outdoor_forward_1, _5 and
  outdoor_45_1 together, earlier settings: 0.635 % to 0.610 %).
- outdoor_45_1, the one outdoor flight on the 45 degree rig, is the worst sequence (0.767 % / 0.0221 deg/m). Its
  principal points come out where Kalibr has them (0.3 px). With all the intrinsics as states its focal lengths
  come out 3.3 and 3.8 px (1.2 and 1.4 %) longer and the error is 0.630 %; one flight of 20 s does not say whether
  that is the rig.
- A shock ends the estimate. indoor_45_9 hits something 38 s into its run (13 and 25 g on the accelerometer,
  39 rad/s on the gyroscope), and a rough landing can do the same (more than 10 g on indoor_forward_7, _11, _12):
  from there the estimated height runs away by metres per second until the run stops with the motors. On every
  public sequence the ground truth ends before the first shock, so the measure does not see it; the last seconds
  of such a trajectory mean nothing.

## 5. Against the leader board

The leader board's six sequences (outdoor_forward_9, _10; indoor_forward_11, _12; indoor_45_3, _16) have no public
ground truth, so the comparison is the same measure on other flights of the same drone in the same places: the
sixteen above. Leader board as of 2026-12-01, translation % / rotation deg/m. The board gives one figure per
sequence and an overall figure over the samples of all six; the means of two and of four below are plain means of
its per-sequence figures.

Outdoors:

| entry | outdoor_forward_9 | outdoor_forward_10 | mean of the two |
|---|---|---|---|
| CrazySLAM | 0.404 / 0.012 | 0.436 / 0.012 | 0.420 / 0.0120 |
| **srif, the four outdoor sequences with public ground truth** | | | **0.425 / 0.0101** (plain mean of the four: 0.509 / 0.0133) |
| SLAM Dunk | 0.506 / 0.015 | 0.403 / 0.012 | 0.455 / 0.0135 |
| Mighty Camera | 0.650 / 0.011 | 0.550 / 0.009 | 0.600 / 0.0100 |
| perception labs | 0.709 / 0.016 | 0.622 / 0.017 | 0.665 / 0.0165 |
| RoboBatonNeo (Mono) | 0.827 / 0.015 | 0.550 / 0.013 | 0.689 / 0.0140 |
| Lenovo_LR_ShangHai | 0.755 / 0.016 | 0.637 / 0.015 | 0.696 / 0.0155 |
| LARVIO BUAA | 0.783 / 0.016 | 0.759 / 0.013 | 0.771 / 0.0145 |
| OpenVINS | 0.862 / 0.015 | 0.905 / 0.018 | 0.883 / 0.0165 |
| zju | 1.030 / 0.020 | 0.877 / 0.018 | 0.954 / 0.0190 |
| VCU Robotics | 0.924 / 0.015 | 1.153 / 0.012 | 1.038 / 0.0135 |
| OSU ETHZ | 1.280 / 0.018 | 0.954 / 0.015 | 1.117 / 0.0165 |
| Leica Geosystems | 1.180 / 0.018 | 1.146 / 0.027 | 1.163 / 0.0225 |

Indoors:

| entry | indoor_forward_11 | indoor_forward_12 | indoor_45_3 | indoor_45_16 | mean of the four |
|---|---|---|---|---|---|
| CrazySLAM | 0.217 / 0.019 | 0.609 / 0.037 | 0.157 / 0.011 | 0.611 / 0.128 | 0.398 / 0.0488 |
| **srif, the twelve indoor sequences with public ground truth** | forward rig, six flights: 0.535 / 0.0195 | | 45 degree rig, six flights: 0.376 / 0.0158 | | **0.458 / 0.0177** (plain mean of the twelve: 0.479 / 0.0186) |
| RoboBatonNeo (Mono) | 0.419 / 0.017 | 0.467 / 0.022 | 0.651 / 0.030 | 0.496 / 0.037 | 0.508 / 0.0265 |
| SLAM Dunk | 0.425 / 0.020 | 0.719 / 0.045 | 0.393 / 0.014 | 0.564 / 0.077 | 0.525 / 0.0390 |
| LARVIO BUAA | 0.632 / 0.022 | 0.731 / 0.037 | 0.603 / 0.044 | 0.345 / 0.045 | 0.578 / 0.0370 |
| zju | 0.944 / 0.039 | 0.660 / 0.040 | 0.389 / 0.028 | 0.391 / 0.064 | 0.596 / 0.0428 |
| Lenovo_LR_ShangHai | 0.748 / 0.020 | 0.577 / 0.039 | 0.490 / 0.012 | 0.679 / 0.119 | 0.623 / 0.0475 |
| OpenVINS | 0.833 / 0.018 | 0.665 / 0.040 | 0.656 / 0.011 | 0.500 / 0.110 | 0.663 / 0.0447 |
| Mighty Camera | 0.572 / 0.015 | 0.479 / 0.015 | 0.786 / 0.033 | 1.046 / 0.022 | 0.721 / 0.0212 |
| perception labs | 0.877 / 0.023 | 1.077 / 0.045 | 0.927 / 0.028 | 0.671 / 0.052 | 0.888 / 0.0370 |
| MEGVII-3D | 1.248 / 0.082 | 0.630 / 0.041 | 0.729 / 0.022 | 1.121 / 0.053 | 0.932 / 0.0495 |
| Leica Geosystems | 0.950 / 0.025 | 1.139 / 0.046 | 1.111 / 0.072 | 0.897 / 0.082 | 1.024 / 0.0563 |
| VCU Robotics | 1.272 / 0.021 | 0.849 / 0.020 | 0.731 / 0.025 | 1.256 / 0.073 | 1.027 / 0.0348 |
| Smart Robotics Lab | 0.596 / 0.023 | 0.845 / 0.044 | 1.104 / 0.041 | 1.599 / 0.110 | 1.036 / 0.0545 |
| OSU ETHZ | 1.476 / 0.021 | 1.102 / 0.040 | 1.303 / 0.040 | 2.105 / 0.055 | 1.496 / 0.0390 |
| Basalt TUM | 2.420 / 0.037 | 4.400 / 0.220 | 0.814 / 0.043 | 6.119 / 0.375 | 3.438 / 0.1688 |
| SJTU-SAA | 5.953 / 0.296 | 5.938 / 0.087 | 1.664 / 0.077 | 3.703 / 0.299 | 4.314 / 0.1898 |

All:

| entry | outdoor (mean of two) | indoor (mean of four) | plain mean of the six | overall, over the samples (the board's ranking) |
|---|---|---|---|---|
| CrazySLAM | 0.420 / 0.0120 | 0.398 / 0.0488 | 0.406 / 0.0365 | 0.375 / 0.017 |
| **srif, sixteen sequences with public ground truth** | 0.425 / 0.0101 | 0.458 / 0.0177 | | **0.448 / 0.0154** |
| SLAM Dunk | 0.455 / 0.0135 | 0.525 / 0.0390 | 0.502 / 0.0305 | 0.457 / 0.018 |
| RoboBatonNeo (Mono) | 0.689 / 0.0140 | 0.508 / 0.0265 | 0.568 / 0.0223 | 0.628 / 0.019 |
| Mighty Camera | 0.600 / 0.0100 | 0.721 / 0.0212 | 0.680 / 0.0175 | 0.631 / 0.016 |
| Lenovo_LR_ShangHai | 0.696 / 0.0155 | 0.623 / 0.0475 | 0.648 / 0.0368 | 0.640 / 0.019 |
| LARVIO BUAA | 0.771 / 0.0145 | 0.578 / 0.0370 | 0.642 / 0.0295 | 0.716 / 0.023 |
| perception labs | 0.665 / 0.0165 | 0.888 / 0.0370 | 0.814 / 0.0302 | 0.752 / 0.023 |
| zju | 0.954 / 0.0190 | 0.596 / 0.0428 | 0.715 / 0.0348 | 0.788 / 0.025 |
| OpenVINS | 0.883 / 0.0165 | 0.663 / 0.0447 | 0.737 / 0.0353 | 0.811 / 0.019 |
| VCU Robotics | 1.038 / 0.0135 | 1.027 / 0.0348 | 1.031 / 0.0277 | 0.983 / 0.018 |
| MEGVII-3D | 1.198 / 0.0245 | 0.932 / 0.0495 | 1.021 / 0.0412 | 1.057 / 0.029 |
| Leica Geosystems | 1.163 / 0.0225 | 1.024 / 0.0563 | 1.071 / 0.0450 | 1.131 / 0.036 |

What this does and does not say:

- Outdoors the estimator is level with the best entry over the samples (0.425 % against 0.420 %) and between the
  second and the third as a plain mean of its four sequences, two of which are short; indoors and overall it is
  between the first and the second entry in translation. Its rotation error is below that of every entry indoors
  (0.0177 deg/m against 0.021 to 0.050 for the first ten; 0.021 to 0.048 without indoor_45_16) and overall (0.0154
  against 0.016 to 0.025), and that of the best outdoors.
- The sequences differ. The board's two outdoor flights are forward-rig flights of 54 and 78 s; two of ours have 18
  and 20 s of ground truth and one is on the 45 degree rig. Indoors the board's per-sequence figures spread as much
  as ours (0.16 to 0.94 % among its first five entries, 0.28 to 0.76 % here), and the last of its four,
  indoor_45_16, has a rotation error of 0.04 to 0.13 deg/m for eight of the first ten entries, more than any of the
  twelve has here: it is a harder flight, or its ground truth is worse.
- No sequence was held out. The outdoor settings were chosen on outdoor_forward_1 and checked on the other three;
  the principal points and the vertical bias walk were found on indoor_45_13, _14, _2 and _9 with their ground
  truth in hand and then run on all sixteen. The board's entries were tuned without their test ground truth. The
  fair number is the one the board would compute.
- The estimator is causal and has no loop closure. The tracks it was given were prepared with the whole recording
  in hand (stereo self-calibration, masks, start and end); done causally, the result is the same (section 6:
  0.445 % / 0.0154 deg/m).

**The leader board's own sequences.** `eval_uzhfpv.sh test CAUSAL=0` runs the six with the same profile and leaves
`<out>/<seq>_batch.lb.txt` (without `CAUSAL=0`: `<seq>_rel.lb.txt`, section 6), the trajectory in the board's format (stamp of the image as distributed, position,
quaternion x y z w of the IMU's pose; `tools/uzhfpv_submit.awk`). All six run to the end (41 to 110 s, 1140 to
2872 poses). The board asks that estimates of its test
sequences are not published, so they are not part of this folder. The test flights have the faults of section 3 like the public ones: the stereo self-calibration
finds 4.5 and 4.9 mrad about the first axis on the two outdoor ones and 6.3 on indoor_forward_12, and the frame of
the drone is in view.

## 6. A causal version

The estimator is causal: the pose of a frame is computed from the images and the inertial samples up to that frame.
The preparation of its input, in the version of sections 3 to 5, was not. Four things looked at the whole recording
before the first frame was tracked. Since 2026-12-03 the scripts replace each by a form that takes nothing from
later than the frame at hand, and `CAUSAL=0` gives the version of sections 3 to 5 again:

| | sections 3 to 5 (`CAUSAL=0`) | the default |
|---|---|---|
| rotation of the second camera | fitted to 200 images spread over the recording (`--xcal 200`), written into the tracks file and used for the cross-camera gate | `--xcal-live`: the tracks file keeps Kalibr's chain; the gate follows a fit of the matches seen so far |
| masks of the drone's frame | from 300 images spread over the recording | `mask --live`: the mask of the images so far, renewed as they come |
| first frame | the quietest second among the first four | 1.2 s after the first image |
| last frame | at the landing, found in the inertial samples of the whole recording (the last frame 1.6 to 3.9 s after it) | the end of the recording |

On the sixteen sequences the two score the same: 0.445 % / 0.0154 deg/m against 0.448 % / 0.0154 deg/m
(`eval_uzhfpv.sh all`, results under the tag `rel`, against `eval_uzhfpv.sh all CAUSAL=0`, tag `batch`; the measure
of section 2).

| sequence | `CAUSAL=0` (sections 3 to 5): samples | translation | rotation | the default: samples | translation | rotation |
|---|---|---|---|---|---|---|
| outdoor_forward_1 | 4252 | 0.422 % | 0.0115 deg/m | 4252 | 0.442 % | 0.0117 deg/m |
| outdoor_forward_3 | 9959 | 0.361 % | 0.0072 deg/m | 9959 | 0.365 % | 0.0068 deg/m |
| outdoor_forward_5 | 1458 | 0.485 % | 0.0123 deg/m | 1458 | 0.504 % | 0.0138 deg/m |
| outdoor_45_1 | 1644 | 0.767 % | 0.0221 deg/m | 1644 | 0.769 % | 0.0226 deg/m |
| indoor_forward_3 | 5199 | 0.322 % | 0.0123 deg/m | 5199 | 0.322 % | 0.0145 deg/m |
| indoor_forward_5 | 404 | 0.639 % | 0.0303 deg/m | 404 | 0.747 % | 0.0195 deg/m |
| indoor_forward_6 | 3000 | 0.760 % | 0.0187 deg/m | 3000 | 0.755 % | 0.0205 deg/m |
| indoor_forward_7 | 6786 | 0.604 % | 0.0266 deg/m | 6786 | 0.581 % | 0.0259 deg/m |
| indoor_forward_9 | 2251 | 0.481 % | 0.0180 deg/m | 2251 | 0.398 % | 0.0149 deg/m |
| indoor_forward_10 | 2507 | 0.552 % | 0.0155 deg/m | 2507 | 0.589 % | 0.0108 deg/m |
| indoor_45_2 | 4554 | 0.310 % | 0.0096 deg/m | 4554 | 0.312 % | 0.0107 deg/m |
| indoor_45_4 | 3578 | 0.447 % | 0.0160 deg/m | 3578 | 0.442 % | 0.0159 deg/m |
| indoor_45_9 | 1631 | 0.551 % | 0.0259 deg/m | 1631 | 0.514 % | 0.0258 deg/m |
| indoor_45_12 | 2371 | 0.444 % | 0.0178 deg/m | 2472 | 0.444 % | 0.0191 deg/m |
| indoor_45_13 | 3227 | 0.283 % | 0.0151 deg/m | 3322 | 0.285 % | 0.0158 deg/m |
| indoor_45_14 | 3739 | 0.350 % | 0.0179 deg/m | 3739 | 0.353 % | 0.0183 deg/m |
| outdoor (4) | 17313 | 0.425 % | 0.0101 deg/m | 17313 | 0.434 % | 0.0101 deg/m |
| indoor forward (6) | 20147 | 0.535 % | 0.0195 deg/m | 20147 | 0.524 % | 0.0189 deg/m |
| indoor 45 (6) | 19100 | 0.376 % | 0.0158 deg/m | 19296 | 0.373 % | 0.0164 deg/m |
| **all sixteen** | 56560 | **0.448 %** | **0.0154 deg/m** | 56756 | **0.445 %** | **0.0154 deg/m** |

No setting of the profile was touched for it. The differences per sequence, in both directions, are of the size
that any change of the set of tracks makes (the tracks differ from the first frame on: another start, other masks
in the first seconds, another gate).

**The rotation of the second camera** (`XLive` in `track/src/klt.rs`). The estimator already has the rotations of
both cameras among its states, so the tracks file can keep Kalibr's chain: what needs the rotation in the tracker
is only the gate of the cross-camera matches (1.5 px from the epipolar line; with Kalibr's chain it refuses most of
them, section 3). Every match that passed the search forwards and back is a row of the same fit as `--xcal`. What
it took to make that work frame by frame:

- Rows are taken only from frames in which the image has moved (median displacement of the tracks above 5 px since
  the last frame that gave rows). A drone at rest shows the same matches in every frame; counted every time, the
  hundreds of frames at rest before the take-off outweigh the flight.
- The fit is over the last 2000 rows, starts at the calibration every time, and uses Tukey's weight with a limit
  that closes from 8 to 4 px: a match farther than that from its epipolar plane has no say. While the drone is
  carried to the start the cameras of the 45 degree rig look at the floor from near, and most cross-camera matches
  there are false, many of them in the same way; a weight that only flattens (Huber, as in `--xcal`) follows
  them 20 to 50 mrad away.
- A fit is accepted when at least 300 of its rows are within 1.5 px and they are 80 % of the rows within 4 px.
- The rotation in use is the median, axis by axis, of all fits accepted so far (from the tenth on; the gate is
  Kalibr's before), and the gate is widened by three sigma of the scatter of those fits at the place of the match.
  One fit sees a second or two of flight: its rotation about the baseline scatters by 0.2 to 0.4 mrad from fit to
  fit (0.9 on indoor_45_9), the other two axes by 0.4 to 3 mrad (5 on indoor_45_9) and, over the floor, by 20 to
  30 mrad for seconds (indoor_45_2).

The estimate is in use from 6 to 12 s after the first image on (frame 150 to 326, when the drone is picked up) and
ends within 0.5 mrad of the fit over the whole recording about the baseline and within 1.5 mrad about the other two
axes, on all sixteen. On the 45 degree rig more cross-camera matches are accepted than with the fit over the whole
recording (23 to 39 per frame against 20 to 34); the gate is also wider there, by the scatter of the fits:

| sequence | whole recording (`--xcal 200`), mrad | `--xcal-live` at the end, mrad | cross-camera matches within 1.5 px, accepted per frame: whole recording | live |
|---|---|---|---|---|
| outdoor_forward_1 | 5.90 2.32 -1.27 | 5.79 3.62 -0.76 | 82 %, 33 per frame | 84 %, 32 per frame |
| outdoor_forward_3 | 6.49 3.80 -1.91 | 6.43 4.61 -1.03 | 89 %, 38 per frame | 90 %, 38 per frame |
| outdoor_forward_5 | 5.06 3.31 -1.77 | 5.11 3.59 -1.57 | 86 %, 33 per frame | 87 %, 32 per frame |
| outdoor_45_1 | 0.89 0.80 -0.76 | 0.97 1.21 -0.86 | 88 %, 45 per frame | 93 %, 45 per frame |
| indoor_forward_3 | 1.44 -0.12 -1.72 | 1.35 0.65 -1.39 | 89 %, 63 per frame | 94 %, 62 per frame |
| indoor_forward_5 | 0.75 6.10 -1.23 | 0.60 6.18 -1.07 | 91 %, 71 per frame | 96 %, 72 per frame |
| indoor_forward_6 | 0.59 6.13 -1.25 | 0.43 6.51 -1.18 | 89 %, 61 per frame | 94 %, 60 per frame |
| indoor_forward_7 | 0.61 5.37 -1.76 | 0.58 5.99 -1.67 | 89 %, 61 per frame | 94 %, 62 per frame |
| indoor_forward_9 | -0.22 6.57 -1.08 | -0.13 7.19 -0.87 | 89 %, 62 per frame | 95 %, 61 per frame |
| indoor_forward_10 | -0.25 7.66 -0.47 | -0.35 7.89 -0.44 | 90 %, 63 per frame | 95 %, 62 per frame |
| indoor_45_2 | -2.07 1.06 0.17 | -2.20 0.92 0.46 | 73 %, 34 per frame | 81 %, 39 per frame |
| indoor_45_4 | -1.58 0.83 0.03 | -1.84 0.94 0.54 | 75 %, 34 per frame | 85 %, 38 per frame |
| indoor_45_9 | -4.40 3.71 0.84 | -4.39 5.14 1.65 | 67 %, 31 per frame | 82 %, 37 per frame |
| indoor_45_12 | -5.57 8.57 4.69 | -5.09 7.79 3.48 | 67 %, 27 per frame | 75 %, 30 per frame |
| indoor_45_13 | -3.99 5.41 2.16 | -3.89 6.88 3.57 | 66 %, 24 per frame | 77 %, 26 per frame |
| indoor_45_14 | -4.06 4.97 1.76 | -3.84 5.68 2.82 | 62 %, 20 per frame | 71 %, 23 per frame |

**The masks** (`make_live` in `track/src/mask.rs`). `srif-track mask --live` goes through the images in time order
(every fifth one) and keeps the sums the mask is made from; when the number of images in which the scene has moved
reaches 30, 45, 68, ... it writes the mask of the images so far, with the time of the last image used. Tracker
(`--mask`) and estimator (`PHMASK`) take the list and use each mask from its time on, none before the first. The
pass is a separate program, but a mask never contains an image later than its own time. On all sixteen the first
mask comes 10 to 16 s after the first image, 4 to 35 s before the take-off (the walk to the start is what makes it
possible). It is generous at first, 5 to 40 % of the image, because 30 images do not yet separate the frame of
the drone from a scene that moved little; the last one of a recording is the size of the mask of the whole
recording (outdoor_forward_1: 9.6 and 0.8 % of the two images, the same as there).

**Start and end.** Every recording is at rest in its first second (the tracker's score of that second is 0.13 to
0.24 on the 22 recordings, against 0.13 to 0.23 for the quietest second of the first four), so the tracks start
1.2 s after the first image, with attitude and gyroscope bias from the second before. The end needs no rule at
all: the recordings stop 0 to 15 s after the landing, and the estimator runs through it. That also covers the two
sequences whose ground truth goes on after the landing found in the inertial samples (indoor_45_12 and _13, by 4.5
and 3 s): they are scored on 2472 and 3322 samples instead of 2371 and 3227.

**Checked.** The tracks of a run that stops at the landing are the first bytes of the tracks of the run that goes
on (indoor_45_12, _13: 8.7 and 8.2 MB), and the poses of the estimator up to there are the same in every digit of
all twenty state columns (1537 and 1471 poses): what comes later does not reach back. Without the new options the
tracks file is the same bytes and the trajectory the same digits as in section 4 (indoor_45_2).

**The leader board's six sequences** (no public ground truth, and nothing of the above was set with them in view)
run the same way. The live fit is in use from frame 131 to 248 on and ends within 0.2 mrad of the
fit over the whole recording about the baseline (0.6 on indoor_45_16) and within 1.1 mrad about the other two axes;
the first masks come 10.5 to 14.4 s after the first image, 8 to 23 s before the take-off. Their trajectories stay
in the work directory (section 5).

**Tried on the way.** A start value for the rotation from the 30 images of the second at rest before the first
frame: 12 mrad wrong about the two weak axes on outdoor_forward_1 (0.470 % against 0.425 % with Kalibr's chain in
the tracks file), and with the rotation about the baseline alone -19 mrad on indoor_45_9, where the fit over the whole
recording gives -4.4. Every match of every frame in one running set of normal equations: on outdoor_45_1 the
estimate after the 300 frames at rest was 135 and 148 mrad off about the weak axes, and 45 % of the matches of the
run ended within the gate against 88 % (23 cross-camera matches per frame against 45). The sixteen sequences,
then still cut at the landing, scored 0.448 % / 0.0151 deg/m even so: the estimator's own rotation states and its
gates carry most of this, and the gate of the tracker decides little. The same weight over an even sample of all
the rows of a run, and the last accepted fit instead of the median, were the two steps between that and the
present form.

**What still comes from outside a run.** Kalibr's calibration files, and the settings of the profile, which were
chosen with the ground truth of these sequences in hand (section 5). No loop closure, no smoothing: the trajectory
is the filter's pose at each frame.

## 7. Commands

    srif/eval_uzhfpv.sh all                               # the sixteen sequences with ground truth, end to end
    srif/eval_uzhfpv.sh                                   # the four outdoor ones (indoor: the twelve indoor ones)
    srif/eval_uzhfpv.sh test                              # the leader board's six sequences (run, not scored)
    srif/eval_uzhfpv.sh all CAUSAL=0                      # the preparation from the whole recording (sections 3 to 5);
                                                          # tracks <seq>_batch_st.txt, results under the tag batch

or step by step

    srif/get_uzhfpv.sh indoor_45_2                        # download (0.5 to 1.3 GB per sequence), convert
    srif/tracks.sh indoor_45_2                            # masks as they come, corner tracks with the live stereo fit
    srif/run.sh rel indoor_45_2 OBSLOG=/dev/null          # estimator (profile uzhfpv), ATE and the relative error
    srif-eval fpv --xyzw <groundtruth.txt> <out>/indoor_45_2_rel.lb.txt --detail
    srif/tools/uzhfpv_pool.sh rel all                     # the runs of a tag pooled over sequences (DETAIL=1: per length)

For the version of sections 3 to 5 step by step: `CAUSAL=0 srif/tracks.sh indoor_45_2` (the masks `<seq>_mask0.png`,
`_mask1.png` and the tracks `<seq>_batch_st.txt`), then `srif/run.sh batch indoor_45_2 OBSLOG=/dev/null CAUSAL=0`.

Data: CC BY-NC-SA 3.0 (UZH Robotics and Perception Group).
