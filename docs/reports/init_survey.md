# How other systems initialize (survey of 2026-11-23, by a sub-agent; kept for reference)

Asked after the start-up divergence of the SRIF on sequence_1_20 and sequence_2_11 (auto-exposure transient while
the wearer starts walking; points two frames old in the solve). Paths: `SD` =
`~/vio_ref/slam_dunk/src/slam_dunk/engine`, `DV` = `~/vio_ref/dm-vio/src`. Scratch scripts and their outputs:
`out/jobs/in_*`.

## Conclusions

1. Neither SLAM Dunk's VIO nor DM-VIO waits for the exposure to settle, and neither admits a point on age alone.
   SLAM Dunk's VIO is stock Basalt started at the first image; on sequence_2_11 it gets through the transient because
   nothing visual enters the solve until 0.8 s, and it still shows a start glitch (3.08 m/s at 0.9 s, the maximum
   speed of the whole run).
2. All nine Aria recordings checked start in the same auto-exposure state (4.978 ms x gain 3, saturated outdoors);
   it converges in 0.1 to 1.85 s depending on the recording. Our fixed start at 0.3 s is inside the transient for
   most of them.
3. Exposure and gain per image are in the `.vrs`; our converter drops them. They are on disk for nine recordings in
   SLAM Dunk's extraction: `~/data/slam_dunk/rec_lamaria/<seq>/cam{0,1}/meta.csv` (timestamp ns, exposure s, gain,
   temperature; cam0 timestamps equal ours). The two cameras expose independently.
4. The exposure metadata does not predict brightness exactly at short exposures (a x1.5 step gives x1.17-1.21 in
   the image; fits brightness proportional to exposure + 0.06 to 0.12 ms; one recording, crude check): usable as a
   start value, not as a hard constraint.
5. No system examined puts a tight zero-velocity prior on a start that may be moving. Basalt / SLAM Dunk put no
   prior on velocity or tilt at all.

## SLAM Dunk VIO (Basalt `SqrtKeypointVioEstimator`, driven by `SD/native/main.cpp`)

- Start: at the first image, no delay, no stationarity test (`SD/native/src/vi_estimator/sqrt_keypoint_vio.cpp:185-220`).
  Attitude from one accelerometer sample (`:197-198`), velocity zero as a value only (`:194-195`), biases zero
  (`main.cpp:128`). Priors: position and yaw 1e8, accelerometer bias sigma 0.32 m/s^2, gyro bias sigma 0.1 rad/s
  (`src/utils/vio_config.cpp:84-86`); none on velocity or roll/pitch. Optimisation once more than 4 states exist
  (`:1021`), IMU propagation only before.
- Points: only at keyframes (fewer than 70 % of tracks attached to landmarks and more than 2 frames since the last,
  `:370-373`, `main.cpp:99`). A track becomes a landmark if it has another observation in a window frame with a
  baseline above 5 cm between the estimated poses and the triangulated inverse distance is in (0, 3) per metre
  (`:414-459`, `main.cpp:103`). No stereo association (track ids per camera, `main.cpp:324`). Landmarks with fewer
  than 2 observations are dropped; landmarks not seen in the current frame are marginalised (`:474-486`). Outliers:
  Huber at 1 px, sigma 0.5 px only (`main.cpp:101-102`).
- Front end: OpenCV pyramidal KLT, no gain compensation, 21 px window, 3 levels, gyro-predicted start
  (`main.cpp:236-269`); rejection on forward-backward error above 0.6 px, `err > 35`, 9 px border (`:272-275`); new
  corners every frame, up to 160 per camera at 23 px spacing. Exposure and gain are used only offline.
- Recovery (`SD/startup_recovery.py:14-22`, `:130-209`): the finished run is judged (99 % of states present, 99th
  percentile speed below 50 m/s); on failure the whole VIO is re-run starting 1 s later, then 5 s later, then at full
  frame rate. Not triggered on sequence_2_11.
- On sequence_2_11: three corners per camera in the saturated first image; no track survives any frame pair from 0 to
  0.4 s in the left camera; first continuing tracks at 0.5 s; first landmarks at 0.8 s (the keyframe at 0.4 s has a
  dead-reckoned baseline of about 2 cm, below the 5 cm threshold).

## DM-VIO

- Visual-only initializer (`DV/dso/FullSystem/CoarseInitializer.cpp`): direct alignment of the first frame's points,
  all at inverse depth 1; translation held at zero until it exceeds 1.7 % of the mean depth ("snap", `:95-96`,
  `:540-551`); done 5 frames after the snap (`:280`). It needs translation, there is no stationarity test. Brightness
  fixed to the exposure ratio if exposures are known (`:65`, `:121-122`, `:170-175`). Gravity: mean accelerometer over
  the last 40 frame intervals. Local TUM-VI run: 29 frames, 1.45 s.
- Failure: RMSE after keyframes 2, 3, 4 above 20, 13, 9 resets the system if within the first 250 frames
  (`FullSystem.cpp:1417-1434`, `DV/main_dmvio_dataset.cpp:262-276`).
- Delayed inertial initialisation: visual-only at arbitrary scale until it succeeds
  (`DV/IMUInitialization/IMUInitSettings.h:121`); coarse initialisation at each keyframe with the visual poses
  fixed, accepted when the scale marginal variance is below 1.0; then pose-graph bundle adjustment on the delayed
  marginalisation graph (delay 100); re-initialisation while the variance is above 0.5; the marginalisation prior is
  replaced when the scale changes by more than 1.02. Local run: first metric scale 6.2 s after the first frame.
- Exposure: photometric calibration (inverse response, vignette) on every image; known exposure times per frame;
  brightness model `I_target = a I_host + b`, `a = exp(a_t - a_h) t_t / t_h` (`DV/dso/util/NumType.h:174-186`),
  used in tracking, tracing and bundle adjustment. Priors on a, b per frame: with calibration and exposure (mode 0)
  weights 1e12 / 1e8 towards 0; with "no or inaccurate exposure" (modes 1, 3) free (`DV/util/MainSettings.cpp:138-161`).
  Tracking is flagged bad if |a| > 1.2 or |b| > 200 (`CoarseTracker.cpp:750-758`). A brightness factor of 1.65 alone
  forces a keyframe (`FullSystem.cpp:1047-1055`); keyframes whose brightness factor to the newest exceeds 2 are
  marginalised (`FullSystemMarginalize.cpp:84-88`). No waiting for exposure to settle (the local scripts pass
  `start=2`). No handling of saturated pixels beyond the gradient threshold, Huber 9 and an energy threshold.
- Point activation: candidates are created only on keyframes (1500 each) and traced along the epipolar line in every
  later frame (`ImmaturePoint.cpp`): out of bounds or scale change outside 0.75-1.5 ends it; two outlier traces in a
  row remove it. Activation only at a keyframe and never for the newest keyframe's own points: eligible if the depth
  interval is below 8 px, the quality (second-best energy more than 2 px away / best) above 3, and
  `idepth_min + idepth_max > 0` (`FullSystem.cpp:648-677`); then a depth-only refinement against all window
  keyframes, rejected if the depth Hessian is below 100 or no residual is an inlier (`FullSystemOptPoint.cpp:56-165`).

## Other systems

V = checked in source by the sub-agent; M = from its memory.

| System | When it starts | How points are admitted | Auto-exposure |
|---|---|---|---|
| MSCKF (`msckf_vio`) | averages the first 200 IMU samples for gyro bias and gravity, implicitly static (V) | a track is used only when lost or when a clone that sees it is removed; at least 3 observations, motion check, triangulation, chi-square gate (V) | nothing specific (M) |
| OpenVINS | static initialiser: 1 s window, quiet then accelerometer excitation, disparity test 1 px; dynamic initialiser off by default (V) | MSCKF features when lost or at the marginalised clone; SLAM features only from tracks longer than 11 clones, at most 25, and only 2 s after start (V) | histogram equalisation or CLAHE before KLT (V) |
| VINS-Mono | waits for a full window; needs a frame pair with over 20 matches and mean parallax over 30 px for SfM, then visual-inertial alignment; retried every 0.1 s (V) | in the optimisation only if seen in at least 2 frames and first seen before the last two (V) | optional CLAHE, fundamental-matrix RANSAC (M) |
| Basalt (upstream) | first frame, one accelerometer sample, zero velocity, weak bias priors only (V) | at keyframes, any two observations with baseline over 5 cm; a stereo pair qualifies at once (V) | flow patches divided by their mean: gain-invariant (V) |
| ORB-SLAM3 | visual map first; IMU initialisation after at least 10 keyframes and 2 s (mono) or 1 s (stereo); refinements at 5 s and 15 s (V) | triangulated between keyframes; culled if found in under 25 % of predicted frames (V) | FAST with adaptive threshold, binary descriptors (M) |
| Kimera-VIO | assumes a stationary start, gravity from the IMU (M, low confidence) | structureless smart factors on tracks at keyframes, RANSAC (M) | nothing specific (M) |

## Exposure in the Aria recordings

Per-image fields in the `.vrs` (projectaria_tools): `exposure_duration` (s), `gain`, `temperature`, `frame_number`,
`arrival_timestamp_ns`, `capture_timestamp_ns`. Range 19 us to 14 ms, gain 1 to 15, sensor OV7251, 20 Hz.
`tools/lamaria_vrs.py:41-48` keeps only the capture time.

sequence_2_11, left camera (t from the first image):

| t (s) | exposure (ms) | gain | image mean | pixels >= 250 |
|---|---|---|---|---|
| 0.00-0.10 | 4.978 | 3 | 255 | 100 % |
| 0.15-0.20 | 3.724 | 1 | 252 | 94 % |
| 0.25-0.30 | 0.912 | 1 | 169 | 30 % |
| 0.35-0.40 | 0.228 | 1 | 95 | 20 % |
| 0.45-0.50 | 0.114 | 1 | 77 | 17 % |
| 0.55-0.85 | 0.076 | 1 | 68 to 58 | 14 to 10 % |
| 0.90-1.55 | 0.114 | 1 | 60-70 | 10-14 % |
| 1.60-2.20 | 0.152 | 1 | 63-66 | 10-11 % |

Exposure x gain falls by a factor of 196 in 0.55 s; our start frame at 0.3 s is 30 % saturated.

| Recording | settled within x1.6 of its value at 2 s after (s) | frame-to-frame changes over 20 % (whole recording) |
|---|---|---|
| R_03_easy | 0.10 | 3 / 3166 |
| R_05_medium | 1.85 | 386 / 6159 |
| R_06_medium | 0.30 | 565 / 7808 |
| R_11_5cp | 0.70 | 424 / 9547 |
| R_12_10cp | 0.50 | 1032 / 20285 |
| sequence_1_19 | 0.65 | 71 / 18352 |
| sequence_1_20 | 1.45 | 84 / 20262 |
| sequence_2_11 | 0.90 | 697 / 23748 |
| sequence_4_11 | 0.20 | 5 / 22541 |

Exposure steps of 25 to 50 % recur hundreds of times in the bright outdoor recordings: not only a start problem.
The benchmark's pseudo ground truth begins 1.1 to 2.05 s after the first image on the control-point recordings.

## The sub-agent's reading: what would address our failure, most direct first

1. Start after the auto-exposure transient, decided from the data (exposure x gain steady over a few frames, low
   saturation). A fixed delay cannot do it (0.1 to 1.85 s), and compensation cannot rescue the frames inside it (the
   dynamic range shifts 12x between 0.3 and 0.6 s).
2. Admit points on depth information, not age (Basalt's 5 cm baseline, DSO's depth Hessian and trace interval,
   MSCKF's finished track with motion check and chi-square gate). Three frames during slow motion or pure rotation
   still carry no depth.
3. No zero-velocity prior at 0.1 m/s without a stationarity test (a walking-speed sigma, or an accelerometer-variance
   test to choose).
4. Brightness compensation in the tracker for the rest of the recording (per-patch mean normalisation; per-frame
   affine a, b with the exposure ratio as start value and a weak prior; a new reference on a large brightness change).
5. A start health check with restart (SLAM Dunk's 1 s / 5 s retries, DM-VIO's reset within 250 frames).
6. Visual-first, delayed inertial initialisation: least direct, it delays metric output by seconds.

Not determined: DM-VIO's behaviour through an Aria transient (it has not been run on Aria); the size of SLAM Dunk's
start error on sequence_2_11 (no ground truth before 1.5 s).
