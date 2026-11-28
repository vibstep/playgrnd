# Exposure time and gain in the VIO (2026-11-24)

Can the estimator make effective use of the per-image exposure time and gain of the Aria recordings? Measured on the
LaMAria recordings with the reference configuration of `srif/run.sh` (runs `E2` = `build/srif_u1`), a copy of the
estimator with experiment switches (`srif/core_expo`, package `srif-expo`, binary `srif_expo`, every switch off by
default), and tools under `tools/` and `out/jobs/ex_*`. **[measured]**: a number from a script named here;
**[reading]**: interpretation. Status file: `out/jobs/ex_status.txt`.

## 1. Conclusions

1. **Little of the system's error is tied to exposure events.** [measured] Exposure x gain steps (> 25 % between
   10 Hz frames; 4-7 % of the frames in bright recordings) account for at most about 2 % of the front end's losses,
   corner or photometric, and that bound includes the scene change that triggers the auto-exposure: frames 0.2 s
   *before* a step lose nearly as much as the step frames, and there is no dose response (steps of 10-25 % and of more
   than x2 lose alike). The ten pieces that carry the heading error in daylight show no excess of correlation
   rejections. Windows with steps have a 1.3-1.5x larger 5 s error on sequence_2_11 and sequence_1_19 (none on
   R_12_10cp), which [reading] goes with the turns and scene changes that move the auto-exposure, not with brightness.
   The exception is the **auto-exposure transient at the start**: on sequence_2_11 the fixed start at 0.3 s sits in it
   and the first 5 s window has a 9.3 deg rotation error.
2. **The photometric front end is already brightness-invariant**, and the metadata cannot improve on it.
   [measured] It fits a gain and an offset per patch and tests a zero-mean normalized correlation. The metadata
   predict the fitted gains well (84 % of their variance at steps, with an offset of 0.02-0.05 ms on the exposure),
   but fixing the gain to the metadata loses 12 % more points, a band around the metadata (-2.4 % window error, not
   significant) **diverges on sequence_2_11 at the start in both samples**, and no gain at all (ablation) loses 17 %
   more points and +0.025 window error: the per-patch fit is what matters, and where image and metadata disagree
   (saturation, transient) the image is right.
3. **Saturation** (no new points on saturated templates): -1.7 % window error on R_01..R_07 (not significant),
   benchmark -1.4 points (two samples, sequence_1_20 worse in both), two of 28 turn-test clips run away, and TUM-VI
   room1 / corridor1 get worse (ATE +13 % / +24 %, two samples). Not worth it. Masking saturated samples inside the
   alignment changes nothing measurable.
4. **Low light** (sequence_4_11, 14 ms at gain 15) is where images limit the front end: 20-37 % of the alignments fail
   the correlation test (2-3 % in daylight), rising with motion blur (13 % below 0.5 px of blur, 37 % above 4 px), and
   photometric points live 0.1 s (median). Admitting weaker correlations when the gain is high keeps points longer
   (+12 %) and makes the estimate worse (score -4 points, two samples). The metadata tell when this regime is on;
   they do not offer a fix within this front end.
5. **Time stamps: centre of exposure, as documented** for exposures of 0.6-14 ms: the camera-gyro offset is flat
   there (0.4-0.75 ms, both pairs of glasses); start-of-exposure stamping (offset growing by half the exposure, +7 ms at
   night) is excluded. **But at the shortest exposures (0.02-0.3 ms, daylight, glasses A) the images look 1-1.5 ms
   later still**, partly per camera, at fixed sensor temperature, within 30 s segments. (Follow-up, section 9: it is the sensor's parasitic light sensitivity: storage nodes keep collecting light until their row is read out; the offset grows from the top to the bottom of the image.) This
   exposure dependence predicts the yaw study's daylight/night split of its time-offset state (Pearson 0.73 over 16
   daylight clips; ~0 at night and on glasses B, as observed). **Correcting for it does not help**: frame times moved
   by the measured amount make the turn test worse (0.530 against 0.506 deg) and the window error mixed (R_05 +0.08,
   R_07 -0.12 %); moved the other way the turn test gets better (0.439, matching the yaw study's +1 ms inertial shift)
   but two clips run away, the window error gets worse (R_06, R_07 +0.25 %) and sequence_2_11 diverges. A time shift is
   not the right model of whatever it is.
6. **Start from the exposure data** (first frame after exposure x gain is steady and saturation low, not before 0.3 s;
   0.35-1.2 s on 7 of 13 recordings): removes the start error where it was (2_11 first window 0.54 m / 9.3 deg -> 0.07 m
   / 0.3 deg, R_07 1.9 -> 0.3 deg) and is neutral on every whole-recording number (window error, benchmark).

**Recommendation.** Take into the system: the exposure data themselves (`expo.csv` with temperature; they cost
nothing and are the right diagnostic), and the start chosen from them (`tools/expo_t0.py` as the tracker's t0, or the
same rule inside the tracker): a small, safe fix of a real failure mode at the start. Do not take: metadata-seeded
brightness compensation (the per-patch fit is better, and the band diverges in the transient), saturation filtering
(TUM-VI regression, run-aways), a gain-dependent correlation threshold (worse), exposure-dependent frame times
(either sign: no consistent gain, the turn test and the window error disagree). Leave the corner tracker as it is
(steps do not hurt it). How sure: the negative results are clear where a variant moves a front-end statistic by
10-20 % or diverges; the window-error differences of 2-3 % are within what four rounding samples can resolve
(p 0.09-0.18 on four samples), and benchmark differences of 1-2 points are noise.

## 2. Measurement of the problem (step 1: no estimator change)

Runs `EX0`: the reference configuration with the copy's diagnostics on (`EXFRLOG` per-frame counters, `EXALLOG` one
line per alignment); their trajectories equal `E2` byte for byte (without the wall-time column) on R_12_10cp,
sequence_4_11, sequence_2_11, sequence_1_19, R_02_easy. Exposure data: `tools/lamaria_expo.py` ->
`~/data/lamaria/<seq>/raw/cam{0,1}/expo.csv`; image statistics (`out/jobs/ex_imgstat.py`, `out/jobs/ex_img/`).
Scripts: `out/jobs/ex_lossstep.py` (losses at steps, placebo), `ex_lossum.py` (share of all losses),
`ex_age.py` (observations and track life against exposure), `ex_winexpo.py` (5 s window error against exposure
events), `ex_pieces.py` (the heading-step pieces of `drift_analysis.md`), `ex_gainfit.py` (fitted patch gain against
the metadata), `ex_zrate.py` (correlation rejections against motion blur). Outputs `out/jobs/ex_*.out`.

### 2.1 The exposure in the five recordings [measured, `ex_survey.py`]

| recording | exposure p5 / p50 / p95 (ms) | gain p50 (p95) | steps of exposure x gain between 10 Hz frames > 25 % / > 50 % |
|---|---|---|---|
| R_12_10cp (day, glasses A) | 0.019 / 0.076 / 0.46 | 1 (1) | 785 / 349 of 10142 (cam0) |
| sequence_2_11 (day, A) | 0.019 / 0.076 / 0.95 | 1 (1) | 587 / 299 of 11873 |
| sequence_4_11 (night, A) | 7.1 / 14 / 14 | 15 (15) | 4 / 2 of 11270 |
| sequence_1_19 (glasses B) | 0.23 / 1.5 / 5.1 | 1 (3) | 125 / 9 of 9175 |
| R_02_easy (indoor) | 2.2 / 4.6 / 5.9 | 3 (5) | 20 / 0 of 1485 |

The exposure is quantized in steps of 19 us: below 0.1 ms every change is a step of 25-100 %.

### 2.2 Losses at exposure steps [measured]

Per 10 Hz frame and camera: corner tracks of the camera alive in the frame before and not continued; photometric
alignments of tracked points in their host camera and their rejections by reason. Frames are classed by the step of
exposure x gain between the two images, and within classes of angular rate. **Placebo**: frames with no step whose
image two frames later (0.2 s) has a step: the auto-exposure follows a change of the scene, so if those frames lose as
much as the step frames, the losses come with the scene change, not with the brightness step.

| | no step (now, nor 0.2 s later) | placebo | step > 25 % |
|---|---|---|---|
| R_12_10cp corners lost per frame (cam0, all rates) | 0.112 | 0.180 | 0.207 |
| sequence_2_11 corners (cam0) | 0.171 | 0.299 | 0.295 |
| sequence_1_19 corners (cam0) | 0.121 | 0.181 | 0.204 |
| R_12_10cp photometric rejected by correlation (cam0, 0.3-1 rad/s) | 0.017 | 0.021 | 0.026 |
| sequence_2_11 the same | 0.023 | 0.029 | 0.033 |

(Figure `expo/ex_fig1_steps.png`, both cameras.) Steps and placebo lose about the same: the excess over frames
without a step is the scene change that triggers the step. There is no dose response: steps of 10-25 % lose as much as
steps of more than x2 (R_12 cam0 corners: 0.189 / 0.211 / 0.183 / 0.228 for 10-25 / 25-50 / 50-100 / > 100 %), and the
brightness-sensitive reason (correlation) moves by 0.5-1 % of the alignments.

**Upper bound on what steps cost** (`ex_lossum.py`: losses at step frames above what frames without a step lose at
the same angular rate, as a share of all losses of the recording; it counts the scene change too):

| | steps > 25 % in % of frames | corners: share of all losses | photometric: share of all rejections | correlation + moved: share of theirs |
|---|---|---|---|---|
| R_12_10cp cam0 / cam1 | 6.7 / 5.0 | 1.8 / 0.7 % | 2.1 / 0.7 % | 1.9 / 0.5 % |
| sequence_2_11 | 4.4 / 4.9 | 2.1 / 1.0 % | 1.6 / 1.1 % | 1.4 / 1.7 % |
| sequence_1_19 | 1.2 / 0.9 | 0.4 / 0.5 % | 0.3 / 0.2 % | 0.1 / 0.0 % |
| R_02_easy | 1.3 / 2.2 | 0.7 / 1.0 % | 0.5 / 0.9 % | 0.2 / 0.0 % |
| sequence_4_11 | 0 | 0 | 0 | 0 |

**The corner tracker (idea d)**: it runs on histogram-equalized images; at steps it loses what the placebo frames
lose (table above) and at most 1-2 % of its losses can be put on steps. Nothing to change; not implemented.

### 2.3 Track life and observations against exposure, gain, saturation [measured, `ex_age.py`]

Per frame, with the angular rate regressed out (Spearman, partial):

- Daylight (R_12, 2_11): the shortest exposures (0.02-0.04 ms: open, sunlit views) have fewer photometric
  observations (R_12: 415 per frame against 479 in the longest quartile) and younger points (mean age 1.15 against
  2.00 s); partial correlation of age with exposure +0.37 (R_12), +0.16 (2_11). [reading] This is the scene (open,
  far, sky), not the brightness handling: correlation rejections are 1-3 % there.
- A high saturated share (2_11, upper quartile 13-42 % of the pixels >= 245) goes with fewer observations (417 against
  453) and more points ending (0.163 against 0.125); partial correlation -0.32 / +0.24.
- Long exposure x gain (low light, indoor dim): sequence_1_19 top quartile (3.3-80 ms x gain) age 1.19 s against
  2.0-2.1 s in the middle; R_02 top quartile 1.43 s against 2.2-2.5 s.
- Night (sequence_4_11, 14 ms x gain 15 throughout): photometric life median 0.1 s, p90 0.5 s (daylight 0.3-0.4 / 1.7-2.5 s);
  41 % of the points seen in a frame end there (daylight 11-15 %). The age falls with the angular rate (Spearman
  -0.54) and correlation rejections are 20-37 % of the alignments (daylight 2-3 %): at less than 0.5 px of motion blur
  (rate x exposure x focal length) 13-19 %, at more than 4 px 37 % (`expo/ex_fig3_blur.png`). Noise floor plus blur.

### 2.4 Do the windows where accuracy is lost coincide with exposure events? [measured, `ex_winexpo.py`, `ex_pieces.py`]

5 s window error (`srif-eval rpe <pgt_imu|pgt> 5 5 ... --interp --snap`, windows of 2 m or more) against the number of
steps > 25 % in the window (both cameras), Spearman (partial, angular rate regressed out):

| | windows | with a step > 25 %: mean error vs without | Spearman with steps | worst 10 windows: steps / all windows |
|---|---|---|---|---|
| R_12_10cp | 103 | 1.39 vs 1.13 % (80 of 103 have one) | +0.02 (-0.01) | 6.4 / 5.6 |
| sequence_2_11 | 142 | 1.63 vs 1.23 % | +0.20 (+0.15) | 6.5 / 3.2 |
| sequence_1_19 | 102 | 1.24 vs 0.84 % | +0.26 (+0.18) | - |
| sequence_4_11 | 126 | (1 window has a step) | - | 0 / 0.02 |

The window error correlates more with the corner loss rate of the window (+0.25 to +0.35) than with steps. The ten 10 s
pieces that carry the heading error (`drift_analysis.md`) have more steps than the average piece (rank 0.60-0.68 on
the daylight recordings, 13.6 against 9.3 steps on 2_11) but **not more correlation rejections** (rank 0.40-0.52):
the photometric front end does not fail there; the pieces are turn-arounds, which change the scene, which moves the
auto-exposure. On sequence_4_11 the heading pieces have more correlation rejections (0.37 against 0.28, rank 0.70):
blur in fast turns at night.

### 2.5 What the front end does with brightness today, and what the metadata knows [measured, `ex_gainfit.py`]

`photo/align.rs`: the target patch's mean is removed and its gain fitted per patch and per iteration
(`al = cov / var`, clamped to [0.5, 2]); the acceptance test is the zero-mean normalized correlation (PHZ 0.75),
invariant to gain and offset; images are square-rooted (PHGAMMA=1), which keeps a gain a gain. So it is already a
per-patch gain + offset fit without metadata (Basalt's normalization plus a fitted gain).

The fitted gains (points tracked from the frame before, per-frame median) follow the metadata: B = gain (exposure +
c), predicted gain sqrt(B_host / B_target); at steps > 10 % the prediction explains 84 % of the variance on R_12 (`expo/ex_fig4_gain.png`) and
2_11 (cam0; 71-74 % cam1), with c = 0.02-0.05 ms (the earlier estimate 0.06-0.12 ms was for the image mean, with
saturation). Every fitted gain is about 7 % above the prediction, at steps and elsewhere (selection: templates are
made on gradient maxima). 3.2-6.6 % of the accepted alignments sit at a clamp (0.5 or 2). Indoor and at night the
metadata explain less (R_02 R2 0.6-0.7 with c at the edge of the grid; sequence_4_11 nothing: no steps).

## 3. The image time stamp and the exposure

**Documentation** [reading, projectaria_tools "Device timestamping" page]: the SLAM (global shutter) cameras' image
timestamps "mark the center of the exposure window" and come from an MCU counter, error bound 19 us.

**Data** [measured, `out/jobs/ex_tdexpo.py`, `ex_tdexpo2.py`, `ex_tdcross.py`; `expo/ex_fig2_td.png`]: the rotation
between consecutive 10 Hz frames from each camera's corner tracks (essential matrix) against the gyroscope integrated
over the same interval shifted by td (frame time = IMU time + td: td > 0 means the image shows the motion of a later
instant than its stamp). One td per exposure class, a gyro bias per 30 s segment, Huber weights; 2 000-6 600 frame
pairs per recording.

| exposure class | 0.02-0.05 ms | 0.26-0.31 ms | 0.6-0.9 ms | 1.2-1.3 ms | 3.2-6.3 ms | 14 ms |
|---|---|---|---|---|---|---|
| sequence_2_11 cam0 / cam1 | +1.79 / +2.27 | +0.76 / +1.17 | +0.51 / +0.70 | | — / +0.35 | |
| R_12_10cp cam0 / cam1 | +1.95 / +2.00 | +1.11 / +0.85 | +0.75 / +0.57 | | | |
| sequence_1_19 (glasses B) | | +0.84 | +0.74 (1.24 ms) | | +0.52 / +0.64 | |
| sequence_1_20 (B) | | +0.92 | +0.73 (1.30 ms) | | +0.64 / +0.68 | |
| R_02_easy, R_03_easy (indoor, A) | | | | | +0.45..+0.72 | |
| sequence_4_11 (night, A) | | | | | +0.49 (6.3 ms) | +0.48 |

(ms; bootstrap / fit sd 0.04-0.2 ms.)

1. **Stamps at the start of the exposure are excluded.** They would add half the exposure: +3.8 ms between 6.3 and
   14 ms on sequence_4_11 (measured: -0.01), +2.6 ms between 0.3 and 5.6 ms on sequence_1_19 (measured: -0.2),
   +1.1 ms on R_03_easy between 4.0 and 6.3 ms (measured: -0.08). From 0.6 to 14 ms td is flat at 0.4-0.75 ms on both
   pairs of glasses. That is what centre-of-exposure stamping predicts.
2. **But below about 0.5 ms td rises, to +1.8-2.3 ms at 0.02-0.05 ms**, on both daylight recordings of glasses A,
   in both cameras. Not the scene or the motion alone: it persists within 30 s segments (only segments holding
   several exposure classes: 1.80 / 0.76 / 0.51 on 2_11), at a fixed sensor temperature (40 degC on 2_11: 1.80 / 0.75 /
   0.50; 28 degC on R_12: 1.83 / 1.03 / 0.75), and grouping the same pairs by angular rate or by time in the recording
   moves td by 0.2-0.4 ms only. On the same frame pairs (same motion, same instants) the camera with the shorter
   exposure shows the larger td on 2_11 (cam0 short / cam1 mid: cam0 +1.87, cam1 +1.28; cam0 mid / cam1 short: cam0
   +0.63, cam1 +1.79); on R_12 the left camera does (2.13 against 1.69) and the right does not (1.20 against 1.21).
   So it is partly a per-camera effect of the exposure and partly shared. The size (1-1.5 ms) is 10-50 times the
   exposure itself: it is not "where in the exposure the stamp is". **Mechanism: see section 9 (parasitic light sensitivity, row-dependent).**
3. **It explains the yaw study's daylight / night split** (`report/yaw_drift.md` section 5: a td state settles at
   +0.7 to +1.7 ms in 9 of 16 daylight clips of glasses A, near 0 at night and on glasses B): the exposure model
   below, applied to the frames of each clip, predicts the clip's td state with Pearson 0.73, slope 1.14 over the 16
   daylight clips (R_12: predicted 1.29 / 0.80 / 0.64 / 1.11 ms against 1.12 / 0.21 / 0.39 / 0.77; sequence_3_18:
   0.24 / 1.17 / 1.26 / 1.23 against 0.03 / 1.14 / 1.45 / 1.21; sequence_2_11: 0.93 / 0.20 / 1.30 / 1.28 against
   0.26 / 0.04 / 1.43 / 1.50), and 0 at night and 0.0-0.1 ms on glasses B, where the states stay at -0.2..+0.3 ms. Sign
   and size: images late by the excess of short exposures. Start-of-exposure stamping would have the opposite
   dependence (late at night by 7 ms).

**Idea (e), tested anyway** (`tools/expo_retime.py`: the least invasive route, the tracks file's frame times moved
and the IMU packets cut again from `raw/imu0/data.csv` exactly as the tracker cuts them: with no shift the output is
the input byte for byte; the estimator is unchanged; the frame time is one per frame, so the shift is the mean of the
two cameras' predicted excesses: d(e) through (0.04 ms, +1.3 ms), (0.27 ms, +0.45 ms), (0.75 ms, 0), linear in log e).
Daylight recordings of glasses A get +0.6 to +1.3 ms on most frames; indoor, night and glasses B nothing.
Runs on retimed tracks are scored on trajectories resampled at the original stamps (`out/jobs/ex_resamp.py`,
`ex_resamp_full.py`: slerp; resampling the reference's own runs reproduces them exactly).

## 4. The ideas, as switches, and what they do

Each switch is off by default in `srif/core_expo` (section 6 lists the code). Accuracy: 5 s window error on R_01..R_07
(mean of the seven `.rpe` summaries, %), four rounding samples (default, `ROWCHUNKS=0`, `SIMD=0`, both) for the
reference, EXSAT=1 and EXGAIN=2, fewer where the table says so; benchmark score (`srif/score.sh`) on sequence_4_11, sequence_2_11,
R_12_10cp, sequence_1_19, sequence_1_20; the turn test (`tools/turntest.sh`, 28 clips, reference 0.506 deg, rounding
samples 0.502-0.506); front-end statistics from `EXFRLOG` and the observation logs (`out/jobs/ex_fe.py`).

### Reference

| | default | ROWCHUNKS=0 | SIMD=0 | SIMD=0 ROWCHUNKS=0 | mean |
|---|---|---|---|---|---|
| R_01..R_07 window error (%) | 0.553 (E2) | 0.544 (EX0r) | 0.530 (EX0s) | 0.544 (EX0q) | 0.543 |
| benchmark: 4_11 / 2_11 / R_12 / 1_19 / 1_20, mean | 51.4 / 45.6 / 58.9 / 80.9 / 85.7, 64.5 | 49.6 / 43.0 / 59.7 / 81.4 / 91.0, 64.9 | | | |

R_02_easy alone moves 0.56-0.66 between samples, R_07 0.73-0.81. Figure `expo/ex_fig5_accuracy.png`.

### (a) Start chosen from the exposure data (`tools/expo_t0.py`, tracks `exA`)

The first image from which, in both cameras, exposure x gain stays within x1.3 over 4 images and the saturated share
(>= 245 in the image circle) is below 15 % in each, not before the fixed 0.3 s (so that only recordings whose exposure
has not settled by then change); rounded up to 0.05 s (`out/jobs/ex_t0.txt`): R_04 0.70, R_05 0.35, R_06 0.50,
R_07 1.20, R_12 0.50, sequence_1_19 0.35, sequence_2_11 0.55 s; 0.30 for the others. Stricter tolerances (x1.15 over
5 images, 5 % saturated) give several seconds on the outdoor recordings, whose exposure never stays that steady and
whose views always hold 2-8 % saturated pixels (lamps, windows, sky). The tracker binary was frozen
(`out/jobs/ex_bin/srif-track`); because it differs from the one that made `rsY` (the epipolar basis change of
2026-11-23 21:33), a control `exR` (same tracker, 0.3 s) was made for every `exA` and the comparison is exA vs exR.

| | R_04 | R_05 | R_06 | R_07 | R_12 score | 2_11 score |
|---|---|---|---|---|---|---|
| exA (window error %, default / ROWCHUNKS=0) | 0.48 / 0.49 | 0.55 / 0.56 | 0.63 / 0.59 | 0.77 / 0.73 | 56.0 | 45.7 |
| exR control | 0.51 / 0.50 | 0.56 / 0.56 | 0.62 / 0.61 | 0.74 / 0.73 | 57.4 | 45.4 |

The start itself improves where the transient was still on at 0.3 s: first 5 s window of sequence_2_11 0.073 m /
0.30 deg against 0.538 m / **9.30 deg** (exR, the same as E2), R_07 0.28 against 1.87 deg, R_04 0.007 against 0.025 m;
elsewhere unchanged. The whole-recording numbers do not move (the 5 s summary leaves out the first second, the
benchmark aligns the trajectory and its control points come later; the 9 deg of the first seconds of 2_11 are a
rotation of the start that the alignment absorbs). [reading] Cheap and safe: it removes a failure mode at the start
without changing anything after it.

### (b) Brightness compensation from the metadata (`EXGAIN`)

`EXGAIN=1`: the gain of the target patch fixed to the metadata ratio sqrt(B_host / B_target), B = gain (exposure +
EXOFF), EXOFF 0.03 ms (section 2.5); `EXGAIN=2`: fitted as now but clamped to [r / 1.25, r x 1.25] around it;
`EXGAIN=3`: no gain at all (offset only; ablation of what the front end does now). Applied to tracking and to the
stereo search at creation.

| | lost per frame (R_01..R_07) | correlation rejections | photometric life (s) | window error % (samples) | mean |
|---|---|---|---|---|---|
| now (fitted, [0.5, 2]) | 53.3 | 11.7 | 0.85 | 0.553 / 0.544 / 0.530 / 0.544 | 0.543 |
| EXGAIN=2 (band around metadata) | 54.8 | 12.3 | 0.82 | 0.517 / 0.531 / 0.534 / 0.537 | 0.530 |
| EXGAIN=1 (metadata only) | 59.5 | 14.1 | 0.75 | 0.546 | |
| EXGAIN=3 (no gain) | 62.5 | 15.0 | 0.71 | 0.567 | |

- The per-patch fit is what makes the front end robust: without it 17 % more losses and +0.025 window error.
  The metadata alone is worse than the fit (+12 % losses).
- EXGAIN=2: -0.013 (-2.4 %) on the window error, not significant (t-test p 0.09 on four samples each).
  **It diverges on sequence_2_11 in both samples** (speed 3 m/s at 3.7 s, 1000 km later): the start of that
  recording is inside the auto-exposure transient (30 % saturated at 0.3 s, exposure falling x4 per 0.1 s), where the
  image brightness does not follow the metadata and the band forces wrong gains. Benchmark (two samples):
  4_11 48.6 / 46.1 (ref 51.4 / 49.6), R_12 50.9 / 54.0 (58.9 / 59.7), 1_19 86.1 / 85.6 (80.9 / 81.4), 1_20 91.3 / 84.5
  (85.7 / 91.0), 2_11 diverged. Turn test: 0.478 against 0.490 on 27 clips (-0.012), one clip ran away (2_11 clip 0).
- Not worth it: the front end's own fit already does what the metadata could do; where they disagree the image is
  right and the metadata wrong.

### (c) Saturated pixels (`EXSAT`)

`EXSAT=1`: a new point is not made where its level-0 template holds a pixel >= 245 (today only the centre pixel is
tested, at 250 in the square-root scale = 243); `EXSAT=2`: samples where template or target is saturated are left out
of the alignment's sums (patch dropped if fewer than half remain); `3` both.

- Front end (R_12, 300 frames, start transient): lost per frame 33.3 -> 31.7 (EXSAT=1), 33.4 (2), 31.6 (3). On
  R_01..R_07 whole: 53.3 -> 53.4 lost, 435 -> 439 photometric observations per frame, life 0.85 -> 0.86 s.
- Window error (EXSAT=1): 0.539 / 0.533 / 0.524 / 0.539, mean 0.534 against 0.543 (-1.7 %, t-test p 0.18); lower on
  R_01 (0.33-0.34 against 0.36-0.37) and R_04 (0.46-0.47 against 0.49-0.50) in every sample, higher on R_07 in three of four.
- Benchmark (two samples): mean 63.4 / 63.2 against 64.5 / 64.9; sequence_1_20 76.7 / 79.3 against 85.7 / 91.0 in
  both, sequence_1_19 86.6 / 83.9 against 80.9 / 81.4, the other three within 1-3 points.
- Turn test: 0.500 against 0.520 on 26 clips (-0.020); **two clips ran away** (R_12 clip 2, sequence_1_20 clip 2;
  the reference's three rounding samples: none).
- **TUM-VI regression guard fails**: room1 ATE 0.034 / 0.034 m against 0.030 / 0.030, corridor1 0.233 / 0.238 against
  0.189 / 0.191 (two samples each).
- `EXSAT=2` (masking in the alignment) changes nothing measurable in the front end; not run further.
- Not worth it in this form.

### (d) Corner tracker across exposure steps

Measured first (section 2.2): steps cost the tracker at most 0.4-2 % of its losses, as much as the scene change around
them explains; it runs on histogram-equalized images. Not changed.

### (e) Exposure-dependent image time (tracks `exT`, `tools/expo_retime.py`; section 3)

- Turn test (scored on trajectories resampled at the original stamps): **0.530 against 0.506 (+0.023, worse)** on all
  28 clips; per full turn on glasses A +0.495 against +0.458. With the sign reversed (`exM`: frames moved earlier by the
  same amounts): 0.439 against 0.493 on 26 clips (-0.054), two clips ran away (R_12 clip 2, 2_11 clip 0). The
  yaw study's uniform +1 ms inertial shift (images effectively earlier) gave 0.438: the same as `exM`, which moves only
  the daylight short-exposure frames.
- Window error (resampled; R_02..R_04 unchanged): R_05 0.63 / 0.65 against 0.56 (all three reference samples),
  R_07 0.64 / 0.66 against 0.74-0.81, R_01, R_06 unchanged; mean 0.537 / 0.546 against 0.553 / 0.544.
- Full-length with the sign reversed (`exM`, resampled): window error R_05 0.64, R_06 0.88, R_07 1.01 against 0.56,
  0.62-0.66, 0.74-0.81; R_12_10cp 1.43 % against 1.19 % (its score 62.1 against 58.9 / 59.7); **sequence_2_11 diverges**.
- [reading] The vision-against-gyro rotations over 0.1 s say that short-exposure images show a later instant than
  their stamps; the heading through turns says the opposite. A time shift is the wrong model for whatever it is (the
  yaw study's reading: an error proportional to the image motion per frame looks like a time offset). Not a fix.

### (f) Low light: correlation threshold by gain (`EXZ`, `EXZG`; not in the original list)

On sequence_4_11, 20-37 % of the alignments fail the correlation test (PHZ 0.75). `EXZ=0.65 EXZG=8`: frames with gain
>= 8 accept from 0.65 (only sequence_4_11 and the dark parts of indoor recordings are affected). Front end: tracked
per frame 322 -> 343, lost 178 -> 157, photometric life 0.25 -> 0.28 s, gated observations 20.5 -> 23.3 per frame.
Accuracy (two samples): window error 2.12 / 2.09 % against 2.07 / 2.14, score 47.1 / 46.2 against 51.4 / 49.6,
ATE 2.85 / 2.97 m against 2.33 / 2.53. Longer tracks, a worse estimate: the matches the lower threshold admits are
worse than none.

## 5. Switches (all off by default) and tools

| switch / tool | what | default |
|---|---|---|
| `EXGAIN=0..3` | gain of the target patch: 0 fitted in [0.5, 2] (as `core`), 1 fixed to the metadata ratio, 2 fitted within [r/EXBAND, r x EXBAND], 3 fixed to 1 | 0 |
| `EXOFF=s`, `EXBAND=x` | brightness model B = gain (exposure + EXOFF); band of EXGAIN=2 | 0.09e-3, 1.25 |
| `EXSAT=bits`, `EXSATV=v` | 1: no new point whose level-0 template holds a pixel >= v; 2: saturated samples left out of the alignment | 0, 245 |
| `EXZ=z`, `EXZG=g` | correlation threshold z for alignments in images with gain >= g | off, 8 |
| `EXFRLOG=f`, `EXALLOG=f` | diagnostics: per-frame counters; one line per alignment (no effect on the estimate) | off |
| `tools/lamaria_expo.py <seq>` | `raw/cam{0,1}/expo.csv`: t_ns, exposure s, gain, temperature degC (from SLAM Dunk's meta.csv or the .vrs) | |
| `tools/expo_t0.py <seq>` | start time of the tracks from the exposure data (idea a) | |
| `tools/expo_retime.py <seq> <in> <out> [--scale s]` | tracks with exposure-dependent frame times, IMU packets cut again (idea e) | |

With every switch off (and with the diagnostics on) `srif_expo` computes what `build/srif_u1` computes: trajectory
(without the wall-time column), observation log and log lines identical on 300 frames of R_01_easy
(`out/jobs/ex_ident.sh`, for both frozen binaries `out/jobs/ex_bin/srif_expo_v1`, `_v2`), and the full-length EX0 runs
(diagnostics on) equal E2 on R_12_10cp, sequence_4_11, sequence_2_11, sequence_1_19, R_02_easy. (The "stereo search
ok / weak / ambiguous" counters of the `photo frame` lines depend on the thread count, by design of the batch in
`track.rs`; they differ between `E2` (4 threads) and runs on 1-2 threads of the same binary, and are statistics only.)

## 6. Code changes (to port), `srif/core_expo` against `srif/core`

- `Cargo.toml`: package `srif-expo`, library `srif_expo`, binary `srif_expo`. `src/main.rs`, `examples/*.rs`: one line
  `extern crate srif_expo as srif;` (the rename only). `W/srif/Cargo.toml`: `"core_expo"` added to `members`.
- `src/photo/expo.rs` (new): the switches (read once in `setup`, nothing is set up and `get()` is None when no EX
  switch is given), `expo.csv` per camera matched to the frames by image file name (`B = gain (exposure + EXOFF)`,
  gain per frame), `Bnd { lo, hi, sat }` and `DEFB` (= 0.5, 2, no masking: what `core` does), `Ex::bnd(hc, born, c,
  fid)`, `Ex::z_thr`, `Ex::sat_template`, the two diagnostic writers.
- `src/photo/mod.rs`: `pub mod expo;`; `photo_setup`: `expo::setup(&ph.dir, &ph.file, ph.o.gamma)` after the image
  list is built; `photo_done`: flush of the diagnostics.
- `src/photo/align.rs`: `Lin` and `AlignOut` carry the gain used (`al`); `linearize_at` = `linearize_at_b(.., &DEFB)`,
  `align` = `align_b(.., &DEFB)`; `linearize_in` takes the `Bnd`: the gain clamp `max(lo).min(hi)` instead of
  `max(0.5).min(2.0)` (the same numbers with DEFB) and, when `sat` is finite and a sample of the template or the target
  reaches it, the masked sums `lin_masked` (scalar); `lin_sums_avx2(.., lo, hi)` (both the f64 and the f32 version,
  and the unit test's call).
- `src/photo/track.rs`: `obs`: `align_b` with `e.bnd(pt.hc, pt.born, c, fid)` when `expo::get()` is set; the
  correlation test against `e.z_thr(c, fid, o.z)`; EXALLOG lines (a closure called in the `lost!` macro and on
  success; it also counts saturated samples of template and target). `stereo_init`: `align_b` with
  `e.bnd(hc, pt.born, oc, pt.born)`. New-point closure in `track`: `e.sat_template(&q.t[0])` rejects the candidate.
  `track`: counters snapshotted after the images are loaded, one EXFRLOG line per frame before the periodic log.
- The GPU front end (`photo/fe_gpu.rs`, feature `cuda`) is not changed: with `GPU=1` the alignments of tracked points
  run on the device and ignore EXGAIN / EXSAT / EXZ.

## 7. What I could not determine

- **The mechanism of the short-exposure time excess** (section 3): found later, section 9. Checked and excluded: start-of-exposure stamping
  (wrong sign and size), sensor temperature (the excess is the same at a fixed temperature), the part of the recording
  (30 s segments), the angular rate (0.2-0.4 ms only). Not excluded: an error of the vision rotations that grows in the
  scenes where exposures are shortest (open, far, bright) and correlates with angular acceleration; something in the
  sensor's timing in its shortest-exposure mode. The per-camera test is ambiguous (clear on sequence_2_11 for both
  cameras, on R_12_10cp for the left camera only). Since moving frame times by it hurts the turn test and moving them
  the other way hurts the window error, I did not pursue a per-camera time model (the estimator has one time per
  frame; a per-camera offset would need a new state).
- **Whether the 2-3 % window-error differences of EXGAIN=2 and EXSAT=1 are real**: three (four) rounding samples give
  p 0.16-0.25. Both fail elsewhere (divergence, TUM-VI), so the question is moot for the recommendation.
- **Blur-aware handling at night.** The data say blur doubles the correlation rejections at night; a template
  blurred along the predicted motion (exposure x image velocity) would be the metadata's natural use there, but it
  needs the host image (the 5 x 5 templates are too small to blur) and was not attempted.
- The start rule's thresholds (x1.3 over 4 images, 15 % saturated) are set by looking at a few recordings; the
  saturated share of 2-8 % that outdoor views always have makes a stricter rule useless. Not tuned.
- The run-aways of turn-test clips (R_12 clip 2, 2_11 clip 0, 1_20 clip 2) under several variants: those clips are
  fragile (the yaw study's ±1 ms shifts also lose one each); counted, not analysed.


## 8. Files written

- Data: `~/data/lamaria/<seq>/raw/cam{0,1}/expo.csv` for the 18 recordings of `R_*` and `sequence_{1_19,1_20,2_11,2_12,
  3_17,3_18,4_10,4_11}` (none of the new `sequence_1_*` folders); nothing existing was changed.
- Tracks: `data/lamaria/<seq>exA*`, `exR*` (R_04..R_07, R_12_10cp, sequence_2_11), `<seq>exT2.txt`, `exM2.txt` (all but
  `<seq>exA2.txt` removed afterwards to free disk, section 12; regenerable with `out/jobs/ex_trk.sh`, `ex_rt.sh`, `ex_rtm.sh`)
  (retimed). For the turn test, whose naming is fixed by `tools/turntest.sh`: `data/lamaria/<seq>yw<id>exT2.txt`,
  `exM2.txt` and the warm copies `...exTw2.txt`, `...exMw2.txt` the test makes from them (prefix `yw`, not `ex`).
- Runs: `out/srif/<seq>_EX*` (EX0 = reference with diagnostics, EX0r/s/q its rounding samples, EXs1*, EXg1/2/3*, EXz*,
  EXa*, EXR*, EXT*, EXM*, and the resampled EXTf, EXTrf, EXMf); turn test `out/srif/<seq>_YWEX*_c<id>.*` (the test's
  own prefix `YW`), tables `out/jobs/yw_tt_EXT.txt`, `yw_tt_EXs1.txt`, `yw_tt_EXg2.txt`, `ex_tt_*.out`.
- Scripts and logs `out/jobs/ex_*` (queues `ex_q{A,B,C}.txt` with their `.log`), frozen binaries `out/jobs/ex_bin/`
  (`srif_expo_v1`, `srif_expo_v2`, `srif-track`), figures `report/expo/ex_fig{1..5}_*.png`.

## 9. Follow-up 1: parasitic light sensitivity explains the short-exposure time excess

### 9.1 Conclusions

1. **The hypothesis holds, by three independent measurements.** [measured] The Aria SLAM cameras' sensor is the
   OmniVision OV7251 (the `.vrs` image configuration says `sensor_model OV7251`). Its storage nodes keep collecting
   light after the global shutter has closed, until their row is read out. The effect has these signatures:
   - **(a) row dependence.** At exposures below 0.1 ms the camera-gyro offset grows from the top of our images to
     the bottom: the bottom third against the top third is +2.05 / +1.62 ms on sequence_2_11 (left / right camera)
     and +2.08 / +0.86 ms on R_12_10cp. Along the image columns the difference is much weaker: +0.06, +0.49, +0.76 ms.
     The difference shrinks with the exposure: +0.75..+1.20 ms at 0.1-0.5 ms, +0.2..+0.55 ms at 0.5-2 ms, and
     +0.28 +- 0.21 ms at night (14 ms), where the model predicts +0.06..+0.12 ms.
   - **(b) brightness.** The images carry an additive exposure offset that grows linearly from the top row to the
     bottom row: from 0.02-0.04 ms to 0.14-0.21 ms. It is measured from the brightness ratio of consecutive images
     across short exposure steps, band by band. Along the columns it is roughly flat (0.05-0.10 ms).
   - **(c) timing.** The model reproduces the measured offset against exposure curve of section 3: chi2 4-7 on 19
     points, against 167 without parasitic light.
   - **Fitted values.** The brightness slope gives eps = 1/PLS-ratio ≈ 1/50 to 1/71 per camera and recording. The
     timing fit gives 1/40 to 1/190, depending on the unknown gap t0, and agrees with the brightness for t0 ≈ 1 ms.
   - **Readout.** It runs along the stored image's y axis: row y = 0 (top) is read first, y = 479 last. This holds in
     both cameras.
   - **What it also explains.** The earlier crude finding "brightness ∝ exposure + 0.06-0.12 ms" is this offset
     averaged over the image.
2. **Adopted values: t_row = 19.0 us, readout 480 rows in 9.1 ms, t0 ≈ 1 ms (0.5-2), eps ≈ 1/65 (1/50-1/100,
   -34 to -40 dB).** This is 25-50 times worse than OmniVision's published shutter efficiency for the OV7251-2B
   variant (99.96 %, about 1/2500). The quoted conditions of that figure were not found, and the base part has no
   published figure. [reading] Plausible causes, none verified: sunlight's near-infrared content (PLS rises steeply
   with wavelength), the 150-degree fisheye (oblique rays at the image periphery, sensor CRA 29 deg), and possibly
   the earlier (non -2B) silicon.
3. **What it means for the estimator.** At 0.02-0.04 ms exposures, the rows read last carry a ghost up to 5-12
   times the true image (eps w / t_e), integrated over the 1-10 ms after the exposure. So bright-daylight images are
   in effect a rolling-shutter smear on top of a global-shutter image.
   - **Effective image time.** Per row it is the centroid: +0.4-0.7 ms at the top, +2.5-3.3 ms at the bottom
     (t_e = 0.04 ms), +1.7-2.0 ms on average.
   - **Why the uniform shift of idea (e) did not help.** A uniform per-frame time shift is wrong in two ways. It is
     row-independent, while the effect goes from 0.4 to 3 ms down the image. It also ignores the smear: at high
     angular rates the ghost spreads over many pixels and pulls the features less. That is measured: the offset falls
     with the angular rate (sequence_2_11: 1.03 / 1.01 / 0.86 ms; R_12 right camera: 1.24 / 0.95 / 0.71 ms by rate
     tertile). So the shift over-corrects exactly in fast turns, where the turn test measures.
   - **Glasses A and B.** They do not differ in their sensors. Glasses B never use exposures below about 0.2 ms in
     these recordings, and its one usable brightness estimate (sequence_1_19, 4 image pairs) gives eps 1/50,
     t0 0.85 ms, like glasses A.

### 9.2 The sensor and its timing (task b)

| item | value | source / how determined |
|---|---|---|
| sensor | OmniVision OV7251, 640 x 480, 3 um OmniPixel3-GS global shutter, b&w, 10-bit | `.vrs` image configuration `sensor_model: OV7251` (camera serial `0072510f...`); product brief v1.6 |
| frame rate | 20 Hz nominal (`nominal_rate_hz 20.0`); our tracks use every second image | `.vrs` |
| exposure | 19 us .. 14.004 ms (`exposure_duration_min/max`), always an integer number of 19.0 us steps (max 737) | `.vrs`, `expo.csv` |
| row time t_row | **19.0 us**: the exposure is set in rows on this sensor ("maximum exposure interval: 502 x tROW" in the brief) and Aria's exposures come in 19.0 us steps; **documented since: Aria's "Temporal alignment" page, 9.12 ms for the last row "specified by the manufacturer"; fit 18.3 +- 0.45 us; see section 14** | brief + data; section 14 |
| full readout | 480 x 19.0 us = **9.12 ms** (documented, section 14); the sensor can read VGA at 120 fps (8.3 ms) | section 14 |
| readout direction | **first row = top of our stored image (y = 0), last = bottom**, both cameras | measured (9.1 a, b); the brief only says "mirror and flip" are programmable |
| gap transfer -> first row, t0 | ~~≈ 1 ms (0.56-1.96 ms in 6 estimates)~~ **0.35 ms (<= 0.44), section 14**: the 1 ms was the black level in the brightness intercept | intercept of the brightness offset / eps (9.4); section 14.3-14.4 |
| time stamp | centre of the exposure (Aria documentation, "Device timestamping") | not documented relative to the readout |
| shutter efficiency / PLS | **not published for the base OV7251**; the OV7251-2B (2019, light guide) is announced with "99.96 % shutter efficiency"; the brief lists an "improved PLS" part number | trade press, OmniVision release; see 9.6 |
| readout fields in the `.vrs` | none: image records have `capture_timestamp_ns`, `arrival_timestamp_ns`, `exposure_duration`, `gain`, `temperature`, `frame_number`, `group_id`, `group_mask`; the configuration has `exposure_duration_min/max`, `gain_min/max`, `gamma_factor` (1.0), `nominal_rate_hz` | projectaria_tools |

Not determined: the orientation of the stored images relative to the sensor's native rows. The data only show
that the readout runs along our y axis from y = 0. Whether the device stores the sensor's rows rotated, mirrored or
as read cannot be told from this, and it does not matter for a model written in our image coordinates.

### 9.3 The model

A global-shutter pixel transfers its charge to a storage node at the end of the exposure, for all rows at once. Row r
is read at w(r) = t0 + r t_row later. Meanwhile its storage node collects light with relative sensitivity eps (eps
= 1/PLS-ratio; GSE = -20 log10 eps dB). With the stamp at the exposure centre and L the irradiance of a scene point:

- signal: S(r) = L (t_e + eps w(r)): an **additive exposure offset c(r) = eps w(r)**, linear in the row;
- content: the true image (weight t_e) plus a **ghost** integrated over [t_e/2, t_e/2 + w(r)] after the stamp
  (weight eps w(r)), smeared by the image motion over that interval;
- centroid time against the stamp: **D(r, t_e) = eps w (t_e + w) / 2 / (t_e + eps w)**. This is about
  eps w^2 / (2 t_e) while eps w << t_e (a 1/t_e law), and saturates at about w/2 when the ghost dominates;
- what a feature tracker sees: a shift of about D(r) x image velocity when the ghost's smear (velocity x w) is
  small against the feature, and less when it is large (the ghost then acts as a low-contrast background);
- the ratio parasitic / true depends on the exposure, not on the scene's brightness. It does depend on anything
  that changes eps: wavelength, incidence angle, possibly temperature.

### 9.4 Against the data (task c, d)

Timing (`out/jobs/ex_plsfit.py`, 19 class means of section 3, one baseline per recording and camera):

| glasses | t0 | eps fitted (chi2 + 1 range) | chi2 / without parasitic light |
|---|---|---|---|
| A | 0 | 1/40 (1/28..1/59) | 3.9 / 166.7 |
| A | 1 ms | 1/96 (1/63..1/127) | 5.0 / 166.7 |
| A | 2 ms | 1/192 (1/159..1/233) | 7.2 / 166.7 |
| B (no exposure below 0.2 ms) | 0..2 ms | 1/120..1/240, weakly constrained | 0.7 / 3.6 |

Row dependence (`out/jobs/ex_tdband.py`: the offset fitted separately for the corner tracks in three bands of the
image, by the tracks' undistorted coordinate; the outer bands are roughly the top / bottom 175 / 150 rows):

| | exposure < 0.1 ms: top / middle / bottom (ms) | bottom - top | 0.1-0.5 ms: bottom - top | 0.5-2 ms |
|---|---|---|---|---|
| sequence_2_11 left | +1.14 / +1.86 / +3.19 | **+2.05 +- 0.22** | +0.92 +- 0.18 | +0.20 +- 0.22 |
| sequence_2_11 right | +1.25 / +2.22 / +2.87 | **+1.62 +- 0.26** | +1.20 +- 0.20 | +0.52 +- 0.25 |
| R_12_10cp left | +0.83 / +1.80 / +2.91 | **+2.08 +- 0.25** | +0.75 +- 0.22 | |
| R_12_10cp right | +1.41 / +1.45 / +2.28 | +0.86 +- 0.40 | +0.90 +- 0.22 | +0.55 +- 0.47 |
| model, eps 1/65, t0 1 ms (row thirds) | +0.65 / +1.91 / +3.31 | +2.67 | +1.27 | +0.62 |
| the same along columns (left / right / left cams) | 2_11 +0.06 +- 0.25, +0.49 +- 0.21; R_12 +0.76 +- 0.33 | | | |
| sequence_4_11 left, 14 ms (night) | +0.37 / +0.51 / +0.65 | +0.28 +- 0.21 (model +0.08) | | |

The measured top-bottom differences are 60-80 % of the model's thirds. The bands are wider than the outer thirds,
and the smear lowers the shift.

Brightness (`out/jobs/ex_plsbright.py`: consecutive images of one camera across an exposure step, both exposures below
0.3 ms, the same gain, slow head; per band, c = (e2 - ratio e1) / (ratio - 1)):

| | pairs | c, top -> bottom band (ms) | linear fit: eps, t0 |
|---|---|---|---|
| R_12_10cp left | 25 | 0.031, 0.041, 0.057, 0.072, 0.086, 0.106, 0.120, 0.145 | 1/71, 1.28 ms |
| R_12_10cp right | 26 | (similar) | 1/71, 1.96 ms |
| sequence_2_11 left | 6 | 0.039 ... 0.171 | 1/52, 0.79 ms |
| R_13_15cp left | 31 | | 1/60, 0.66 ms |
| sequence_3_17 left | 21 | 0.021 ... 0.136 | 1/70, 0.56 ms |
| sequence_1_19 left (glasses B, exposures < 1.2 ms, ratio >= 1.2) | 4 | 0.033 ... 0.210 | 1/50, 0.85 ms |
| along the columns (R_12 left) | | 0.068 ... 0.101 (flat-ish) | |

Exposure, not brightness (`out/jobs/ex_tdbright.py`, pairs with both exposures <= 0.04 ms, by image-mean tertile):
- sequence_2_11: mean levels 48 / 68 / 92 give +1.84 / +1.94 / +1.87 ms: no dependence, as the model predicts;
- R_12_10cp: mean levels 45 / 54 / 66 give +1.78 / +1.93 / +2.36 ms: a mild rise, +0.58 +- 0.2 ms.

Falsifiers, and their status:
- row dependence of the offset: present, with the right sign and size (the readout direction was not known
  beforehand; the data fixed it, and the brightness test agrees independently);
- no dependence on the scene's brightness at a fixed exposure: holds on 2_11, holds approximately on R_12;
- a smear rather than a pure shift: the offset falls with the angular rate, as a smeared ghost should;
- glasses A against B: no difference in the sensor (B never uses such short exposures);
- left against right: both show it, the right camera of R_12 less clearly.

### 9.5 How it could be modelled later (task e; not implemented)

1. **Calibration**: per camera, eps and t0 (t_row = 19.0 us fixed). Estimate them once offline from the images
   with the brightness test of 9.4, or online as two calibration states per camera.
2. **Per-observation time** (the main term): an observation at pixel row y of an image with exposure t_e gets the
   time stamp + D(y, t_e). The estimator evaluates its pose by first-order propagation from the frame state, as
   rolling-shutter VIO does: R(t + d) ≈ R(t) Exp(w d) with the gyro rate, p(t + d) ≈ p + v d. d is known, so this
   is a change of the observation function, plus small Jacobian terms in v and bg. The tracks file cannot carry it
   (one time per frame); the estimator's observation needs the row of the pixel and the image's exposure.
3. **Smear**: multiply d by an attenuation s(u) that depends on the predicted image speed u (pixels per ms).
   s ≈ 1 while u w is below the feature scale (a few pixels), falling to roughly feature scale / (u w) beyond it.
   Better, for the photometric front end, model the patch: predicted target = (t_e I + eps ∫_0^w I(x - u τ) dτ) /
   (t_e + eps w), a known 1-D box blur of weight eps w along u. That needs templates larger than the 5 x 5 patch, or
   resampling of the host image.
4. **Weight**: inflate the observation noise where the ghost weight eps w / t_e is large and u w exceeds a pixel,
   or drop those observations. Bright daylight, bottom rows and fast turns are where the corrections are least
   certain.
5. **Brightness**: with c(y) = eps w(y), the metadata predict the image brightness per row. This would make a
   metadata-based gain (idea b) consistent at short exposures; it did not help as it was.
6. **Test**: the turn test on daylight clips (glasses A) and the row-band offset of 9.4. After the correction the
   band differences should vanish.

### 9.6 Literature and sources (task a)

- PLS / GSE definitions and their dependence on storage time: Shen, Johnson, Ispasoiu (ON Semiconductor), "Global
  Shutter Efficiency Improvement to >100dB in Advanced Global Shutter Imager with Correction Processing", IISW 2019.
  - The traditional definition: PLS = storage-diode signal / photodiode signal, GSE = 1/PLS.
  - The "practical effective shutter efficiency" GSE_eff = 1 / (PLS x T_f / T_PD), which worsens for short
    integration and long storage. It is the relation used here, with the per-row storage time instead of T_f.
  - GSE is "low and non-uniform from blue to infrared light", worst at long wavelengths.
  - Corrections exist: subtracting a storage-node-only frame, or a reference storage node.
  ([pdf](https://imagesensors.org/Past%20Workshops/2019%20Workshop/2019%20Papers/R53.pdf))
- Typical values for a modern global-shutter pixel: 1/PLS = 7700 at 530 nm, 3600 at 450 nm, 2600 at 600 nm (2.8 um
  pixel, 2018). The paper notes that light reaching the memory node makes "the lower part of the picture" (later-read
  rows) brighter. ([Sensors 2018, PMC5855103](https://pmc.ncbi.nlm.nih.gov/articles/PMC5855103))
- A gated sensor: PLS about 1/8.5e7 at 405 nm against 1/1.4e4 at 650 nm, i.e. a strong wavelength dependence.
  ([PMC4970049](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4970049/))
- Angular dependence: Theuwissen et al., "Case study of a global shutter CIS, part 1: angular dependency of the light
  sensitivity" (IEEE TED 2022), with part 2 on PLS. Light guides improve the angular dependence of both sensitivity and
  PLS (Sensors 2018, PubMed 29232824). ([TU Delft](https://research.tudelft.nl/files/119257065/Case_Study_of_a_Global_Shutter_CIS_Part_1_Angular_Dependency_of_the_Light_Sensitivity.pdf))
- Industry notes on the artifact:
  - IDS: global-shutter ghost / phantom images outdoors in sunlight at exposures of about 10-30 us
    ([IDS](https://en.ids-imaging.com/kb-article/tech-article-rolling-shutter-sensors.html)).
  - Balluff: the PLS effect matters when exposure and readout times are of the same order, and shrinks with longer
    exposures ([Balluff](https://www.balluff.com/en-us/document/doc-19548006)).
- OV7251: product brief v1.6 (VGA at 120 fps, 3 um OmniPixel3-GS, "maximum exposure interval: 502 x tROW",
  programmable mirror/flip, no PLS figure) ([OmniVision](https://www.ovt.com/products/ov7251/)). OV7251-2B release
  (2019): "99.96 % shutter efficiency" with a light guide
  ([OmniVision press release](https://www.ovt.com/press-releases/omnivision-expands-machine-vision-global-shutter-image-sensor-family-with-new-lightguide-integrated-sensor-for-improved-optical-performance-and-shutter-efficiency/)).
- Aria: SLAM cameras 640 x 480, global shutter, 150 deg HFOV fisheye (Project Aria paper, arXiv 2308.13561). Stamps
  at the centre of exposure (projectaria_tools "Device timestamping"). Gen 1 dynamic range 70 dB (Meta's Aria Gen 2
  blog).
- **In VO / SLAM or camera calibration I found no work that treats PLS** as a source of timing error or as a
  row-dependent ghost. The neighbours are rolling-shutter VIO and calibration (e.g. arXiv 2108.07200, which notes
  that camera-IMU calibration usually assumes a global shutter) and photometric calibration (arXiv 1705.04300,
  1710.02081).
- Not found: the OV7251 datasheet with register-level timing (line length, readout order) and its PLS; the
  wavelength of the OV7251-2B figure; whether Aria uses the -2B variant. Flagged, not guessed.

## 10. Follow-up 2: indoor/outdoor transitions

### 10.1 Conclusions

1. **Doors cost points, but not accuracy.** [measured] There are 7 door transitions (sequence_2_12, sequence_3_17)
   and 3 passages through arches (glasses B).
   - Within 1 s across a door only 13 % of the photometric points survive (controls at the same angular rate: 43 %),
     and 19 % of the corner tracks (56 %).
   - The front end makes 78 new points per frame instead of 51, and the points seen are younger: 0.78 against 1.35 s.
   - Yet the 5 s windows containing a door have **no larger error**: 1.70 against 2.16 % for their controls, rotation
     error 0.205 against 0.191 deg.
   - On sequence_2_12 and sequence_3_17 the windows within 5 s of a door carry 0.3 % and 0.2 % of the summed squared
     window error (3.3 % and 1.5 % of the windows), and 2.3 % and 0.5 % of the squared rotation error. **Transitions
     do not matter for the error of these runs.** [reading] The losses are replaced fast enough: new points come in
     at once, and the inertial prediction bridges the second in which few old points survive.
2. **What fails at a door is the correlation test and the motion check, not the view.**
   - Photometric losses by correlation rise from 25 per frame 6 s before the exposure crossing to 47 at the crossing
     (controls 17), and fall to about 11 by +5 s. Losses by "moved too far" rise from 5 to 12.
   - Losses by leaving the image are *not* elevated (44 + 15 against 44 + 22). The angular rate is the controls'
     (0.56 rad/s): people do not turn more while passing a door, and motion is not the cause.
   - Geometry changes: median inverse depth of the stereo corners 0.20 /m before against 0.09 /m after, mostly going
     out. The saturated share of the left image peaks at the crossing (0.12 against 0.07-0.08 before).
   - **Saturation is not what makes the alignments fail.** Near doors, 29 % (sequence_2_12) and 22 % (sequence_3_17)
     of the correlation and motion rejections involve a saturated pixel. So do 28 % and 35 % of the alignments that
     were *accepted* there (controls: 7 % and 17 % of the rejections, 9 % and 19 % of the accepted). Clipped patches are common at doors, but they are not
     rejected more often than unclipped ones.
   - The rejected points are young (median 2 frames since creation) and are made on whatever has gradient near the
     door.
3. **The other exposure transitions are not passages.** Four of the 14 detected transitions are the wearer looking
   down at shaded cobblestones, or a hand near the lens. They cost no more than their controls in survival
   (0.36 against 0.43). Their windows have a larger error than their rate-matched controls: 1.98 against 1.25 %,
   with the head turning fast in both (1.09 against 1.03 rad/s). There are only 4 cases. The exposure metadata detect a change of
   *view* as readily as a change of *place*.
4. **Ranking of causes at doors (dominant first):**
   - (i) the appearance change of everything near the door (frame, occlusions, parallax: correlation and motion
     failures at an unchanged rate of leaving the image);
   - (ii) saturation, present in a quarter to a third of the patches near a door but not over-represented in the
     rejections;
   - (iii) motion: none.
   An exposure fix could at most address (ii); there is no accuracy to gain from it in these recordings.

### 10.2 The test set (task a)

`expo/transitions.txt` (`out/jobs/ex_trans.py`), 14 transitions; the left camera's images at -3, -1, -0.3, 0, +0.3,
+1, +3 s around each were looked at.
- Rule: B = exposure x gain of the left camera, smoothed by a 2 s running median. Outdoor regime B < 0.4 ms, indoor
  B > 2 ms. A transition is a crossing of B = 0.9 ms with 70 % of [-10, -3] s in one regime and 70 % of [+3, +10] s in
  the other.
- The ramp lasts 2.2-7.1 s (from the last image within x1.5 of the level before to the first within x1.5 of the
  level after). The right camera crosses within -3.7..+2.3 s.
- Kinds, by eye: **door** 7 (sequence_2_12 at 589 s in, 657 s out, 816 s in, 878 s out; sequence_3_17 at 204, 477,
  1585 s, all out); **passage** 3 (arches: sequence_1_19 370 s out, sequence_1_20 241 s out, 344 s in); **view** 4
  (sequence_1_19 293 s, sequence_1_20 255, 306, 334 s).
- What the images show:
  - From inside, the doorway is blown out for 1-3 s while the exposure is still on the interior: 3_17 at 204 and
    477 s; 2_12 at 878 s.
  - From outside, the interior is crushed to black until the exposure has ramped up, and the camera then sees a
    near wall or corridor: 2_12 at 589 and 816 s.
  - The auto-exposure lags the change of view by about 1-3 s.
- Recordings without transitions in this sense: R_01..R_04 (indoor throughout), R_05..R_07, R_11..R_13, 2_11, 3_18
  (outdoor, with shade dips), 4_10, 4_11 (night: no daylight regime).

### 10.3 Measurements (task b; `out/jobs/ex_transan.py`, `ex_transprof.py`, `ex_transkind.py`, `ex_doorsat.py`)

Runs: reference configuration with the front-end diagnostics. These are `EX0` for sequence_1_19, sequence_2_12 and
sequence_3_17 (2_12 and 3_17 newly run: their trajectories equal E2 byte for byte), and `EX0r` for sequence_1_20.
Controls: 20 windows per transition in the same recording, more than 20 s from any transition, with the mean angular
rate over the 3 s window within x1.3 of the transition's.

| per kind: transition / controls | door (7) | passage (3) | view (4) |
|---|---|---|---|
| angular rate over +-1.5 s (rad/s) | 0.56 / 0.58 | 0.60 / 0.63 | 1.09 / 1.03 |
| corner tracks surviving 1 s across | 0.19 / 0.56 | 0.31 / 0.49 | 0.38 / 0.38 |
| photometric points surviving 1 s across | 0.13 / 0.43 | 0.33 / 0.39 | 0.36 / 0.43 |
| the same over 3 s | 0.01 / 0.15 | 0.08 / 0.13 | 0.03 / 0.13 |
| photometric / corner observations per frame (+-5 s) | 418 / 125 against 430 / 101 | 437 / 133 against 450 / 130 | 475 / 134 against 473 / 126 |
| mean age of the photometric points seen (s) | 0.78 / 1.35 | 0.98 / 1.30 | 1.46 / 1.55 |
| new photometric points per frame | 78 / 51 | 61 / 54 | 48 / 50 |
| lost per frame: projection + off-image | 59 / 66 | 64 / 93 | 114 / 115 |
| lost per frame: correlation + moved | 32 / 17 | 24 / 20 | 16 / 17 |
| gated observations per frame | 21.7 / 21.2 | 17.7 / 14.8 | 11.9 / 13.5 |
| median inverse depth of the stereo corners before -> after (1/m) | 0.20 -> 0.09 | 0.13 -> 0.23 | 0.23 -> 0.58 |
| saturated share (left + right) before -> after | 0.085 -> 0.110 | 0.092 -> 0.042 | 0.057 -> 0.042 |
| dark share (<= 5) before -> after | 0.009 -> 0.002 | 0.001 -> 0.001 | 0.002 -> 0.001 |
| 5 s window error containing it (%) | 1.70 / 2.16 | 1.65 / 0.86 | 1.98 / 1.25 |
| 5 s window rotation error (deg) | 0.205 / 0.191 | 0.133 / 0.133 | 0.322 / 0.191 |

Profiles around the crossing (door mean, per frame): correlation + moved losses go 24, 29, 34, 28, 33, 43,
42, 34, 28, 27, 18, 11 from -5.75 s to +5.25 s in 1 s steps (controls 17). New points 67 -> 99 at -0.75 s -> 43.
Corner losses 18 -> 33 -> 10. Saturated share 0.07 -> 0.12. Rate flat at 0.4-0.7 rad/s.

Share of the error (windows of 5 s, step 1 s, starting within 5 s of a transition; any kind):

| recording | windows near a transition | share of summed squared window error | of squared rotation error |
|---|---|---|---|
| sequence_1_19 | 3.5 % | 10.4 % | 4.1 % |
| sequence_1_20 | 4.9 % | 4.2 % | 7.7 % |
| sequence_2_12 (4 doors) | 3.3 % | 0.3 % | 2.3 % |
| sequence_3_17 (3 doors) | 1.5 % | 0.2 % | 0.5 % |

Saturation in the rejected alignments (`ex_doorsat.py`, door windows of +-6 s against frames more than 20 s from any
transition):

| | alignments | rejected: correlation / moved | rejections with a saturated sample | accepted with a saturated sample | rejections with the gain at a clamp |
|---|---|---|---|---|---|
| sequence_2_12, 4 doors | 229 k | 3.5 % / 2.2 % | 28.7 % | 27.5 % | 42.9 % |
| its controls | 7.3 M | 2.2 % / 0.9 % | 7.2 % | 9.4 % | 43.0 % |
| sequence_3_17, 3 doors | 173 k | 4.6 % / 2.3 % | 21.5 % | 35.3 % | 42.7 % |
| its controls | 8.2 M | 2.7 % / 1.4 % | 17.4 % | 18.9 % | 47.4 % |

(runs `EX0a`, `EX0b` with the alignment log: the same trajectories as E2 byte for byte.)

### 10.4 Causes (task c)

- **Geometry** (a near door frame, occlusion, the view behind changing): this is the reading of the correlation and
  motion failures at an unchanged rate of leaving the image and unchanged angular rate, together with the depth change
  from 5 m to 11 m median. No exposure handling can recover these points.
- **Photometric** (saturation, exposure lag): the doorway is blown out for 1-3 s, and the saturated share rises from
  0.07-0.08 to 0.12 at the crossing. Clipped patches are no more likely to be rejected than the others (10.3). So
  saturation is present but is not what makes alignments fail; the ZNCC test with a fitted gain tolerates the ramp. This is the part an exposure-aware front
  end could address: masking, no point creation in the clipped region, or a lower correlation threshold during a ramp.
- **Motion**: not elevated at doors (0.56 against 0.58 rad/s). At "view" changes the head turns fast (1.1 rad/s), and
  the error there goes with the turning, as everywhere else (section 2.4).
- Whether transitions matter: not in these runs. Doors carry 0.2-0.3 % of the squared window error, and their windows
  are no worse than their controls.

### 10.5 What other systems do about abrupt illumination change (task d, brief)

- **Exposure control for VO**: choose exposure for the tracker, not for the viewer.
  - Shim, Lee, Kweon, IROS 2014, and Shim et al. TCSVT 2019 (arXiv 1708.07338): exposure that maximizes image
    gradient information.
  - Zhang, Forster, Scaramuzza, ICRA 2017, "Active exposure control for robust VO in HDR environments": a
    photometric-response-based controller, tested with ORB-SLAM2, DSO and SVO 2.0, better than the built-in
    auto-exposure in HDR scenes.
  - Tomasi, Wagstaff, Waslander, Kelly, RA-L 2021 (arXiv 2102.04341): a network predicts gain and exposure that
    maximize matchable features between consecutive frames; it handles tunnel transitions better than earlier
    controllers.
  - Not applicable to recorded data. Relevant to how Aria is configured for future recordings: its auto-exposure
    ramps over 2-7 s at doors.
- **Photometric calibration and affine brightness models**:
  - DSO / DM-VIO: per-frame affine brightness, exposure-aware (Engel et al., arXiv 1607.02555).
  - Online photometric calibration of auto-exposure video (Bergmann, Wang, Cremers, RA-L 2018, arXiv 1710.02081).
  - The same failure modes analysed in arXiv 1705.04300.
  - Our front end already has per-patch gain and offset with a ZNCC acceptance test, which is the robust version of
    this (section 2.5).
- **Illumination-robust costs**: Park, Schöps, Pollefeys, ICRA 2017, "Illumination change robustness in direct
  visual SLAM", compares cost functions (ZNCC, census, gradient-based, ...) under illumination change. Alismail,
  Kaess, Browning, Lucey, RA-L 2017, "Direct VO in low light using binary descriptors" (bit-planes).
- **HDR / multi-exposure** capture (alternating exposures, sensor HDR) needs control of the camera. Aria Gen 2's
  global-shutter sensor is announced with 120 dB against Gen 1's 70 dB, so for Gen 2 recordings the door problem
  should shrink at the source.
- **Re-acquisition after the transition**: descriptor-based relocalization against points seen before (ORB-SLAM's
  map reuse), or our own REACQ (re-finding lost points by their predicted position). It helps only for points seen
  again after the door. Passing through a door, the view behind is not revisited soon, so it can help at most for the
  points on the door frame and the floor near it.

Applicable to our front end, given 10.2-10.4:

- **Do not create points in the blown-out or crushed side of the image during the ramp.** In the first 1-3 s after a
  door, new points are made on whatever has gradient; they live 0.4-0.8 s on average. The ramp is predictable from
  the metadata: the exposure keeps changing in the same direction.
- **Lower the correlation threshold during an exposure ramp only**, not globally. Unlike EXZ at night, this is a
  short, detectable period.
- **Keep the corner tracks' anchors** on the side of the image that stays exposed. The tracker's equalization makes
  steps harmless (section 2.2), but a ramp that clips half of the image removes that half's gradients.

## 11. Future experiments, ranked by expected gain (not implemented)

1. **Per-observation image time from the parasitic-light model** (section 9.5, items 1-3). Each observation gets
   stamp + D(row, t_e), attenuated by the image speed. Judge: the turn test's daylight clips of glasses A and the
   row-band offset of 9.4, which should flatten. Why first: it is a real, measured timing error of 0.4-3 ms, largest in
   exactly the bright, fast-turning conditions where the heading steps of the yaw study happen. The yaw study's turn
   test is sensitive to 1 ms. Expected gain: uncertain, possibly part of the glasses-A daylight turn coefficient. It is
   the only exposure-related lead left with a physical model behind it.
2. **Down-weight what the parasitic ghost corrupts.** A switch that inflates the observation sigma with the ghost
   weight eps w(row) / t_e and the predicted smear (image speed x w). Cheap; it tests (1)'s premise without the time
   model. Expected gain: small to moderate in daylight turns.
3. **Calibrate eps and t0 per camera**: offline with `ex_plsbright.py` on more image pairs, or online as two
   calibration states. Needed only if (1) or (2) help. Also check eps against the incidence angle (radius in the
   image), which the angle dependence of PLS predicts.
4. **Photometric model with the per-row offset** (B(row) = gain (t_e + eps w(row))) for any metadata-based
   brightness handling. It removes the reason EXGAIN failed at short exposures. Expected gain on accuracy: none
   measurable (the per-patch fit already copes), so low priority.
5. **Door handling** (ramp-aware point creation; a correlation threshold lowered only during an exposure ramp;
   re-acquisition of door-frame points). Expected gain on accuracy: none in these recordings. Doors cost points but
   no error. Worth doing only if a later configuration is shown to suffer at doors.
6. **For future recordings** (not this data): exposures below about 0.2 ms are what makes the Aria Gen 1 SLAM cameras
   partly rolling-shutter. A neutral-density filter, or an auto-exposure limit that prefers gain below 1 (not
   available) or longer exposures, would remove the effect at the source. Gen 2's newer sensor may not have it.

## 12. Files of the follow-ups

- Scripts:
  - parasitic light: `out/jobs/ex_tdband.py` (offset per image band), `ex_plsbright.py` (exposure offset per band
    from image pairs), `ex_plsfit.py` (model fit), `ex_tdbright.py` (brightness at a fixed exposure);
  - transitions: `ex_trans.py` (detection; writes `report/expo/transitions.txt`), `ex_expotl.py`, `ex_transimg.py`,
    `ex_transan.py`, `ex_transprof.py`, `ex_transkind.py`, `ex_doorsat.py`.
- Outputs: `out/jobs/ex_tdband_*.out`, `ex_plsbright_*.out`, `ex_plsfit.out`, `ex_transan_all.out`,
  `ex_transkind.out`, `ex_doorsat_*.out`; caches `out/jobs/ex_td/*band.npz`, `ex_transan*.npy`. Downloaded
  datasheets: `out/jobs/ex_dl/` (untrusted, text extracted with pdftotext only).
- New runs: `out/srif/sequence_2_12_EX0`, `sequence_3_17_EX0` (reference with diagnostics), and `..._EX0a`, `..._EX0b`
  (the same, with the alignment log `.exal.gz`); all equal E2.
- Disk: `out/jobs/ex_cleanup.sh` removed 17 GB of this study's own intermediate files, all regenerable:
  - the observation logs of the variant runs (those of EX0 and EX0r are kept);
  - the full-length control and retimed tracks `exR*`, `exT2`, `exM2`;
  - the per-camera files of `exA` (`<seq>exA2.txt` is kept).

## 13. Follow-up 3: parasitic light in the TUM-VI cameras (quick test)

**Conclusions.**

1. **Not affected at anything like Aria's level.** [measured] On outdoors6 (both cameras, 167 image pairs) the
   additive exposure offset does not grow along the rows or along the columns. Its slope is -0.020 / -0.012 us per
   image row and -0.041 / -0.035 us per column (+- 0.006-0.013), against +0.27-0.38 us per row on Aria. The offset
   changes across the image by less than about 0.01 ms, against 0.12-0.18 ms on Aria. So the sensitivity ratio is
   below about 1/800-1/1700 (depending on the unknown readout time of 8-16.7 ms), at least 10-25 times better than
   Aria's 1/65, and compatible with the 3000:1 quoted for the presumed sensor.
2. **What this still allows at the shortest exposures** (model of 9.3; 0.024 ms is outdoors1's minimum, 0.053 ms its
   median):
   - at the quoted 1/3000: a bottom-row delay of 0.4-1.6 ms at 0.024 ms (image mean 0.14-0.55 ms) and 0.2-0.8 ms at
     0.053 ms;
   - at the upper bound 1/1700: 0.7-2.4 ms (mean 0.2-0.9 ms) at 0.024 ms.
   The brightness test cannot see this: it is below its resolution of about 0.01 ms of offset.
3. **Could it matter for our TUM-VI outdoors results?** [reading] Probably not much. The image-mean shift is at most
   a few tenths of a millisecond at the median exposure of the shortest-exposure recordings, against 1-2 ms on Aria.
   But it is not excluded at the shortest frames; a row-band time test would be needed to exclude it.

**Choice of the recording** (`out/jobs/ex_tumscan.py`, `ex_tumscan.out`; the two cameras share their exposure):

| sequence | minimum / median exposure (ms) | frames < 0.1 / < 0.05 ms | step pairs (both < 0.3 ms, ratio >= 1.5, slow head) |
|---|---|---|---|
| outdoors1 | 0.024 / 0.053 | 80 % / 42 % | 3 |
| outdoors2 | 0.028 / 0.067 | 52 % / 47 % | 7 |
| outdoors6 | 0.029 / 0.071 | 68 % / 8 % | **37** |
| outdoors8 | 0.029 / 0.059 | 71 % / 29 % | 2 |
| magistrale1 | 0.024 / 0.309 | 10 % / 6 % | 32 |
| outdoors3, 4, 5, 7 | 0.06-0.27 minimum | 0-17 % below 0.1 ms | 0 |
| room1, corridor1, slides1 | 0.51-1.03 minimum (slides1 0.04) | ~0 | 0-1 |

- outdoors6 has the most usable pairs at short exposures. With the criteria relaxed to ratio >= 1.2 and
  gyro < 0.4 rad/s it gives 167 pairs per camera, at a median exposure of 0.085 ms.
- outdoors1 (the shortest exposures) was run as a check: 40 pairs, median 0.069 ms. Its offsets show no slope
  either (-0.026 +- 0.120 us per row), but are noisier.

**Method** (`out/jobs/ex_tumpls.py`; the brightness test of 9.4, made robust to a black level):
- Images are 512 x 512, 16-bit, in steps of 4 DN, saturating at 65520. The response is linear: `pcalib.txt` is the
  identity.
- Model: I = V k L (t_e + c) + b, with V the vignette and b a black level. Per band of 64 rows and of 64 columns,
  the 20-90 % quantiles of the unsaturated pixels of the two images are matched linearly: I2 = s I1 + d.
  - The slope s = (e2 + c)/(e1 + c) does not depend on b (d = b (1 - s)), and the vignette cancels.
  - c = (e2 - s e1)/(s - 1); median and bootstrap sd over the pairs.
- outdoors6, left / right camera, c (ms) per band, top to bottom:
  - left: 0.013, 0.016, 0.039, 0.049, 0.021, 0.015, 0.011, 0.011;
  - right: 0.012, 0.018, 0.041, 0.045, 0.015, 0.011, 0.012, 0.011 (+- 0.001-0.010).
- The same along the columns, left to right:
  - left: 0.031 ... 0.009;
  - right: 0.029 ... 0.010.
- [reading] The common bump in bands 2-3 and the drift along the columns are the same in both cameras, so they come
  from the scene (horizon and sky in those bands), not from a readout. What remains everywhere is a small constant of
  0.01-0.02 ms: an offset of the exposure metadata or a residual of the response, not row-dependent.
- The black-level estimate d/(1 - s) is -300 DN (0.5 % of full scale); it is noisy and absorbed by the method anyway.
- The row-band time test (ex_tdband.py) was **skipped**: the brightness test shows no effect to localize, and it would
  need TUM-VI corner tracks per camera and the offset fit per band.

**Not verified:**
- The sensor: the UI-3241LE-M-GL is a 1280 x 1024, 5.3 um, e2v global-shutter camera (IDS, reseller pages). The
  EV76C560 is the 1280 x 1024 / 5.3 um e2v sensor of other IDS models (UI-1240LE, UI-5241LE), but no source names it
  for the UI-3241LE. The "3000:1 global shutter" figure for the EV76C560 is a trade-press quote without a definition
  (photonics.com); the datasheet could not be read.
- The readout direction and time: no slope was found, so the data cannot tell them. 60 fps at full resolution means at
  most 16.7 ms for 1024 rows.
- The 512 x 512 images: the TUM VI paper gives the recording as 1024 x 1024 at 20 Hz (arXiv 1804.06120). I did not
  find whether the 512 x 512 version was binned or resampled; either way each image row covers 2 sensor rows (or
  columns).

## 14. Row time and readout of the SLAM cameras: where the values come from (2026-11-25)

Scripts `out/jobs/rt_*.py`, outputs `rt_*.out`; downloaded documents (text extraction only) in `out/jobs/rt_dl/`.
Marks: **[doc]** documented (source named), **[measured]**, **[reading]** my interpretation.

### 14.1 Verdict

1. **Row time 19.0 us and readout 9.12 ms are documented by Meta for these cameras** [doc]. Project Aria Tools,
   "Temporal alignment of sensor data", section "Images formation temporal model: rolling shutter and PLS artifact":
   "The readout time of the last row Delta_dt_pls, i.e. the time a pixel on the last row still accumulates
   electrons before being discharged is specified by the manufacturer as being 9.12ms. The ratio S_pls of the
   sensitivity during readout over the sensitivity during regular exposure was estimated to be ~0.01". Their
   suggested pixel time is t = t_image + 1/2 r S_pls (1 + r_e) / (1 + r_e S_pls), r = 9.12 ms x row / H,
   r_e = r / exposure: **exactly our D(r, t_e) of 9.3 with t_row = 9.12 ms / 480 = 19.0 us, t0 = 0, eps = 0.01**.
   The page does not say which end is read first (ours: y = 0 first, measured in 9.1). Our 19.0 us (from the exposure
   steps) was right; the readout time in use (9.1 ms) is right.
2. **The open driver's line time is 19.33 us, not 19.0** [doc, Linux `drivers/media/i2c/ov7251.c`]: every VGA mode has
   HTS 928 at a 48 MHz system clock (VTS 1724 / 860 / 572 for 30 / 60.14 / 90.43 fps): 928 / 48 MHz = 19.33 us,
   480 rows = 9.28 ms. Aria's register settings are not public; its exposures are exact multiples of 19.000 us
   (to 1e-14 in every record) and Meta's 9.12 ms = 480 x 19.0 us, so Aria either runs a 19.0 us line (e.g. HTS 912 at
   48 MHz) or reports a rounded constant. [reading] The 1.7 % between the two is below what the data resolve.
3. **The data agree with 19.0 us** [measured, 14.4]: the joint fit of row time, gap, sensitivity and smear to the
   row-band x exposure x rate table of 10 camera-recordings gives t_row = **18.3 +- 0.45 us** (scaled sd); 19.0 us
   costs delta chi2 = 3 (1.5 sd); the right camera alone 18.8 +- 0.5 us. 15 us or less is excluded
   (delta chi2 > 100).
4. **The gap t0 is about 0.35 ms, not 1 ms** [measured]: (a) the frames' arrival times bound it: the last row
   arrives 9.55-9.59 ms after the end of the exposure in every recording, at every exposure (14.3), so
   t0 <= 9.57 - 9.12 = **0.44 ms** (less any transfer latency); (b) the timing fit with t_row = 19.0 us gives
   t0 = **0.35 +- 0.10 ms** (right camera 0.29 +- 0.13; left camera 0.88 +- 0.25, poorly determined: its bottom band
   has few points); (c) the "t0 ~ 1 ms" of 9.4 came from the intercept of the brightness test, which is a black-level
   artefact: with the black level removed (quantile matching, `rt_plsbright2.py`) the intercept is 0 +- 0.01-0.03 ms
   on all recordings (black level 4-8 DN), so the brightness test says nothing about t0. Meta's model has t0 = 0.
5. **Sensitivity eps about 1/90 (1/70-1/100), smear length about 0.8 px** [measured]: with t_row = 19.0 us and
   t0 = 0.35 ms the timing gives eps = 1/89 (+-9 %) and l = 0.79 +- 0.05 px (photometric points); eps and t0 trade
   (correlation -0.84: 1/69 at t0 = 0, 1/97 at t0 = 0.46). Meta: "~0.01". The brightness slope (ratio of means
   0.27-0.32 us per row; black-level-free 0.25-0.45, noisier) says eps x t_row is 1.2-1.5 times what the timing
   gives (0.21 us per row): a tension of about 2 sd that I did not resolve (fitting both together moves t0 to
   0.14-0.32 ms and eps to 1/65-1/71, chi2 +8).
6. **The values in use over-correct** [measured]: eps 1/65, t0 1 ms, smear 1.2 px: chi2 2072 against 1435 for the
   fitted set on 1042 cells. Along the rows (what turns the heading) the correction in use is too strong by 7 %
   (19 us exposure) to 47 % (1 ms) without smear, and about twice too strong for photometric points at 1 rad/s and
   0.1 ms with the smear lengths (table 14.5).

| quantity | value | source | confidence |
|---|---|---|---|
| row time t_row | **19.0 us** | [doc] Aria: 9.12 ms / 480 rows "specified by the manufacturer"; exposure steps of exactly 19.000 us; [measured] fit 18.3 +- 0.45 us | high (the driver's 19.33 us not excluded) |
| readout of 480 rows | **9.12 ms** | [doc] Aria, as above | high |
| first row read | y = 0 of the stored image, both cameras | [measured] 9.1 | high |
| gap end of exposure -> first row, t0 | **0.35 ms (0-0.44)** | [measured] arrival bound <= 0.44 ms; timing fit 0.35 +- 0.10 ms; [doc] Meta's model: 0 | medium |
| exposure unit | whole rows of 19.0 us (1 to 737 rows) | [measured] every record; the sensor allows 1/16 row (driver: register = lines << 4), Aria does not use it | high |
| sensitivity eps | **1/90 (1/70-1/100)** | [measured] timing fit; [doc] Meta "~0.01"; brightness 1/60-1/71 | medium |
| smear length l (photometric 5 x 5 patches) | **0.8 px** | [measured] fit | medium (a model parameter) |
| smear length, corner tracks | not measured (5 px assumed in the runs) | | none |

### 14.2 Documents and drivers

- **Aria documentation** [doc]: "Temporal alignment of sensor data" (above; saved `rt_dl/aria_temporal_alignment.txt`,
  formulas from the page's TeX). Also: RGB rolling-shutter readout "16.26ms for the full resolution (2880 x 2880)
  and 5ms for the binned/cropped configuration (1408 x 1408)", per-pixel time t + (row / H - 0.5) x readout (needed
  later for the RGB camera). "Device timestamping": SLAM cameras "triggered at regular rate", stamps at the centre of
  exposure from an MCU counter, error "upper-bounded by 19us" (one row). Hardware spec: SLAM cameras global shutter,
  max 30 fps. projectaria_tools: `CameraCalibration`
  has an optional `readOutTimeSec` "from reading the first pixel to last pixel"; the SLAM cameras have none.
- **The `.vrs` files** [measured, `rt_vrsmeta_2_11.out`, `rt_arrival.out`]: image configuration fields as in 9.2
  (no line time); the per-image metadata have a field `readout_duration_s`, **0.0 in every record** of both SLAM
  cameras and of the RGB camera; also `arrival_timestamp_ns`, `processing_start_timestamp_ns` (= capture),
  `frame_number`. File tags: firmware 3.32.1, hardware DVT-S, nothing on the cameras' timing.
- **OV7251** [doc]: product briefs (OmniVision PB v2.0; Infineon-hosted copy; chipsmall listing): VGA 120 fps,
  "maximum exposure interval: 502 x tROW", input clock 6-27 MHz, no line time, no PLS figure; the full datasheet is
  not public. **Linux driver** (`drivers/media/i2c/ov7251.c`, saved `rt_dl/ov7251.c`): HTS `0x380c/d` = 0x03a0 = 928
  in all modes, VTS `0x380e/f` = 0x06bc / 0x035c / 0x023c = 1724 / 860 / 572, frame intervals 30 / 60.14 / 90.43 fps
  (= 48 MHz / 928 / VTS); input 19.2 or 24 MHz to the same PLL2 output; pixel rate 48 MHz (240 MHz link) or 63.84 MHz
  (319.2 MHz link); exposure `0x3500-02` in lines with 4 fractional bits (`set_exposure` writes the value << 4),
  maximum VTS - 20; lower frame rates by more lines (`vblank` control), the line length is fixed
  (`OV7251_FIXED_PPL 928`). [reading] 20 Hz at 19.33 us would be VTS 2586; at 19.0 us, VTS 2632. **Luxonis**
  (`docs.luxonis.com/hardware/sensors/OV7251`): 640 x 480 at up to 99 fps, minimum exposure 7 us manual / 20 us auto:
  [reading] consistent with a ~19.3 us line and ~520 lines per frame.
- **What t0 could physically be** [reading]: the driver keeps exposure <= VTS - 20 lines, so there are about 20 lines
  (0.38 ms) of fixed overhead in a frame; a gap of that order between the global transfer and the first row read
  is what the arrival bound and the fit allow. Not documented.

### 14.3 The arrival times bound the gap [measured, `rt_arrival.py`, `rt_arrival.out`]

On sequence_2_11, R_12_10cp, sequence_4_11, R_03_easy (device A) and sequence_1_19 (B), both cameras, every image:

- capture stamps lie on a fixed 50 ms grid whatever the exposure (residual against the exposure 0.000 ms/ms, rms
  0-6 us), and both cameras carry the same stamp when their exposures differ: the exposures are centred on the
  trigger;
- arrival - capture = 9.59-9.72 ms + 0.39-0.51 x exposure, and the arrival difference of the two cameras follows half
  their exposure difference (slope 0.41-0.50): the readout follows the end of each camera's own exposure;
- **arrival - end of exposure: lower envelope (1st percentile) 9.55-9.59 ms**, the same from 0.02 to 14 ms of
  exposure and on both devices (medians 9.57-9.74 ms).

So the last row reaches the processor at most 9.57 ms after the exposure ends: t0 + 480 t_row + transfer <= 9.57 ms.
With 480 x 19.0 us = 9.12 ms, t0 <= 0.45 ms (with the driver's 19.33 us, <= 0.29 ms). t0 = 1 ms would need a row time
below 17.8 us. [reading] The sensor streams each row as it is read (MIPI, one lane), so the transfer adds about a row.

### 14.4 The joint fit [measured, `rt_tdband.py`, `rt_tdfit.py`; `rt_tdfit.out`, `rt_tdfit_c0.out`, `rt_tdfit_c1.out`, `rt_tdfit_bright.out`]

**Measurement.** The method of `pl_tdband.py` (estimator-independent): the photometric observations of the stored
runs (`out/srif/<seq>_EX0.obs`, `sequence_3_18_S3r.obs`), per pair of consecutive tracked frames and per band of 80
image rows (6 bands) the rotation from the essential matrix of that band's points, against the gyroscope shifted by
td; one td per band x exposure bin (19 / 38 / 57 / 76-114 / 133-300 us / 0.3-0.7 / 0.7-2 / 2-14 ms, both frames in
the bin) x rate bin (< 15 / 15-30 / 30-60 / > 60 deg/s), a gyro bias per 30 s and band. Recordings: sequence_2_11,
R_12_10cp, sequence_2_12, sequence_3_17, sequence_3_18, both cameras (sunlit, device A): 1042 cells with >= 40 pairs.
**How the motion problem is resolved:** td is only measurable with motion, and the smear grows with it; instead of
extrapolating each cell to zero rate, every cell is predicted by the forward model averaged over its own pairs (their
rows, exposures and pixel speeds; weight |J|^2 as in the td fit), with the smear attenuation of the estimator
(`PLSSMEARP`, `pl_tdband.att`) and its length l as a free parameter; the slow cells (< 15 and 15-30 deg/s) carry
the clean information on t_row, the fast ones on l. One baseline per camera-recording (the camera-IMU offset).

**Raw evidence for the row time** [measured]: at 19 us exposure and 15-60 deg/s the offset rises along the rows by
7-9.5 us per row on the right cameras (e.g. sequence_3_18 right, 30-60 deg/s: +0.81 +1.29 +1.73 +2.75 +3.37 +4.10 ms
over the six bands, sd 0.08-0.13) and 6-7.5 us per row on the left ones; above 60 deg/s 2-6 us per row. In the
ghost-dominated limit the slope is t_row / 2 x (ghost fraction): 9.5 us per row at most for 19.0 us.

**Fits** (chi2 on 1042 cells, sd floor 0.05 ms per cell; the best chi2 / dof is 1.38, so the sd below are scaled by
1.18 where quoted in the text):

| fixed | chi2 | t_row (us) | t0 (ms) | 1/eps | l (px) |
|---|---|---|---|---|---|
| in use: 19.0, 1, 1/65, 1.2 | 2072.5 | | | | |
| in use without smear | 2570.3 | | | | |
| Aria doc: 19.0, 0, 1/100, no smear | 1846.7 | | | | |
| Aria doc + smear | 1517.7 | | | | 0.87 |
| t_row 19.0, t0 0 | 1451.5 | | | 69 | 0.66 |
| t_row 19.0, t0 0.46 (arrival bound) | 1436.8 | | | 97 | 0.83 |
| **t_row 19.0** | **1435.4** | | **0.35 +- 0.09** | **89** | **0.79 +- 0.05** |
| t0 0 | 1451.5 | 19.02 +- 0.35 | | 69 | 0.66 |
| none | 1432.3 | 18.32 +- 0.38 | 0.40 +- 0.09 | 79 | 0.74 +- 0.05 |
| none, no smear | 1693.9 | 19.63 | 0.96 | 197 | |
| profile t_row 13 / 15 / 17 / 18 / 19 us | 1739 / 1538 / 1447 / 1433 / 1435 | | 1.14 / 0.81 / 0.53 / 0.43 / 0.35 | 41 / 49 / 63 / 74 / 89 | |

Correlations (all free): t_row ~ 1/eps -0.65, t0 ~ 1/eps -0.41, 1/eps ~ l -0.91, t_row ~ t0 -0.30. Best determined
combination: mostly eps with l (the strength of the effect at moderate rates); worst: t0 against eps against l.
Per camera (t_row free / fixed 19.0): right cameras 18.76 +- 0.43 us, t0 0.33 / 0.29 ms, 1/eps 76 / 78, l 0.76 / 0.78;
left cameras 16.1 +- 1.0 us, t0 0.69 / 0.88 ms, 1/eps 83 / 168, l 0.72 / 1.04 (the left cameras' bottom band is
nearly empty in these recordings: their t0 and eps are poorly separated). With the brightness slopes as five more
data (`--bright`): t_row 18.01 +- 0.32, t0 0.32, 1/eps 65; with t_row 19.0: t0 0.14 +- 0.06, 1/eps 71 (chi2 +8 over the
timing alone). Residuals of the fit (t_row 19.0, t0 0) by exposure x rate: within +-0.1 ms in most cells, bottom - top
within +-0.3 ms except 38 us above 60 deg/s (+1.1 ms, few pairs).

**Consistency check (task 2a)** [measured]: brightness and timing agree on the row time and on the readout direction;
they disagree by a factor 1.2-1.5 on eps x t_row (brightness 0.27-0.32 us per row, timing 0.21); the old t0 of 1 ms
was the brightness intercept, which is the black level. The per-band tables of 9.4 / `parasitic_light.md` 3.1 (row
thirds, three exposure classes) are coarser averages of the same kind of cells; I did not refit them separately.

### 14.5 What it changes (task 2c) [measured, `rt_dtable.py`, `rt_dtable.out`]

D (ms after the stamp) at rows 0 / 240 / 479; no smear | with smear at 1 rad/s of heading rate (0.235 px/ms along
the rows):

| t_e | in use (19.0 us, 1 ms, 1/65), no smear | in use, l = 1.2 px, 1 rad/s | fitted (19.0 us, 0.35 ms, 1/89), no smear | fitted, l = 0.8 px, 1 rad/s | Aria doc (19.0, 0, 1/100), no smear |
|---|---|---|---|---|---|
| 19 us | 0.23 / 2.28 / 4.51 | 0.23 / 2.26 / 4.45 | 0.03 / 1.83 / 4.02 | 0.03 / 1.76 / 3.76 | 0.00 / 1.62 / 3.77 |
| 57 us | 0.11 / 1.69 / 3.72 | 0.11 / 1.60 / 3.39 | 0.01 / 1.22 / 3.09 | 0.01 / 1.05 / 2.04 | 0.00 / 1.03 / 2.82 |
| 0.1 ms | 0.07 / 1.31 / 3.10 | 0.07 / 1.19 / 2.54 | 0.01 / 0.89 / 2.46 | 0.01 / 0.70 / 1.24 | 0.00 / 0.73 / 2.19 |
| 0.3 ms | 0.03 / 0.65 / 1.78 | 0.03 / 0.54 / 1.08 | 0.00 / 0.41 / 1.28 | 0.00 / 0.28 / 0.43 | 0.00 / 0.32 / 1.09 |
| 1 ms | 0.02 / 0.26 / 0.75 | 0.02 / 0.20 / 0.37 | 0.00 / 0.15 / 0.50 | 0.00 / 0.10 / 0.14 | 0.00 / 0.12 / 0.42 |

- Top-to-bottom difference (what skews the image along the rows and turns the heading), in use against fitted,
  without smear: 4.28 / 3.98 ms at 19 us (+7 %), 3.60 / 3.08 (+17 %) at 57 us, 3.03 / 2.45 (+24 %) at 0.1 ms,
  1.74 / 1.27 (+37 %) at 0.3 ms, 0.73 / 0.50 (+47 %) at 1 ms. With the smear at 1 rad/s (photometric points, in use
  l = 1.2, fitted 0.8): 4.22 / 3.73 (+13 %), 3.28 / 2.03 (+62 %), 2.46 / 1.23 (+100 %), 1.05 / 0.43, 0.36 / 0.14 ms.
  **The correction in use over-corrects the row slope**, slightly at the shortest exposures and slow motion, by a
  factor up to two at 0.1-1 ms in turns. The uniform part (row 0) is also smaller: 0.03 against 0.23 ms at 19 us.
- At 4 rad/s (0.94 px/ms) both smear models leave 0.1-1.3 ms (in use) and 0.03-0.43 ms (fitted): little either way.

**Switch values to try** (estimator `PLS*`, `W/srif/core/README.md` "Parasitic light row time"):

- **fitted, common to both cameras**: `PLS=1 PLSROW=19.0 PLST0=0.35 PLST01=0.35 PLSEPS=89 PLSEPS1=89 PLSSMEARP=0.8`
  (keep `PLSSMEAR=5` for the corner tracks: not measured here);
- right camera's own values for camera 1 (the better determined): `PLST01=0.3 PLSEPS1=78 PLSSMEARP=0.8`;
- Meta's model with fitted smear (the documented values): `PLST0=0 PLST01=0 PLSEPS=100 PLSEPS1=100 PLSSMEARP=0.87`;
- the t0 = 0 fit: `PLST0=0 PLST01=0 PLSEPS=69 PLSEPS1=69 PLSSMEARP=0.66`.
The three differ from each other by less than they differ from the values in use (chi2 1435-1518 against 2072).

### 14.6 Not determined

- Aria's actual sensor registers (HTS, VTS, PLL): 19.0 us against the driver's 19.33 us is not resolved by the data
  (fit 18.3 +- 0.45 us, right cameras 18.8 +- 0.5).
- t0 is bounded (<= 0.44 ms) and fitted (0.35 +- 0.10 ms); it is not documented, and the left cameras alone want
  more (0.7-0.9 ms, poorly determined, above the bound).
- The factor 1.2-1.5 between the brightness slope and the timing's eps x t_row: possibly the smear model (it fixes how
  much of the ghost the tracker follows), the patch photometry, or an exposure-dependent black level; not resolved.
- The smear length of the corner tracks (too few per band in the logs; 5 px stays an assumption).
- Glasses B: no exposures below 0.1 ms, so no band fit; its brightness slope (sequence_1_19, 4 pairs) is like A's.
- The analysis integrates the gyro with the left-rectangle rule of `pl_tdband.py` (section 15): this moves every td by
  the same +0.47 ms and is absorbed by the baselines; nothing above depends on it.

### 14.7 The fitted values in the estimator (turn test, rate test, full length) [measured]

`build/srif_u5`, current default (Aria profile through `out/jobs/st2_wrap.sh`, VIARULE=1), only the PLS values changed
(`out/jobs/rt_wrap.sh`, which applies them after the profile; `out/jobs/rt_campaign.sh`). a = values in use (eps 1/65,
t0 1 ms, `PLSSMEARP=1.2`, `PLSSMEAR=5`; the runs `PRP0`, bit-identical to `srif_u5`; second rounding sample `PRP0R`,
`ROWCHUNKS=0`); b = the fit (`PLST0=0.35 PLST01=0.35 PLSEPS=89 PLSEPS1=89 PLSSMEARP=0.8`); c = Meta's model
(`PLST0=0 PLSEPS=100 PLSSMEARP=0.87`); d = the t0 = 0 fit (`PLST0=0 PLSEPS=69 PLSSMEARP=0.66`); b12 / c12 = b / c
with the smear length in use (1.2 px). `PLSSMEAR=5` (corner tracks) everywhere.

**Turn test** (`out/jobs/st2_tt_<tag>.txt`; groups and paired differences `out/jobs/rt_ttgroups.py`; deg, mean |err|
and mean signed err of the clips; diverged clips excluded from the pairs):

| | all (28) | A day (16) | A night (4) | B (8) | paired against a, A day: abs / signed |
|---|---|---|---|---|---|
| a (`PRP0`) | 0.184 | 0.156 / -0.069 | 0.473 / +0.328 | 0.095 / +0.060 | |
| a, 2nd sample (`PRP0R`) | 0.190 | 0.164 / -0.071 | 0.490 / +0.325 | 0.094 / +0.054 | +0.008 +- 0.004 / -0.002 +- 0.005 |
| b (fit) | 0.205 (27; R_12_10cp clip 5 diverged) | 0.188 / -0.083 (15 clips; a on the same 15: 0.136 / -0.043) | 0.503 / +0.337 | 0.089 / +0.056 | **+0.052 +- 0.017** / -0.040 +- 0.021 |
| c (Meta) | 0.217 | 0.216 / -0.121 | 0.472 / +0.332 | 0.095 / +0.060 | **+0.059 +- 0.027** / -0.052 +- 0.029 |
| d (t0 = 0 fit) | 0.222 | 0.226 / -0.122 | 0.465 / +0.320 | 0.091 / +0.059 | **+0.069 +- 0.027** / -0.053 +- 0.031 |
| b12 (fit's eps, t0; smear 1.2 px) | 0.185 | 0.156 / -0.067 | 0.485 / +0.330 | 0.095 / +0.060 | -0.001 +- 0.019 / +0.002 +- 0.020 |
| c12 (Meta's eps, t0; smear 1.2 px) | 0.198 | 0.184 / -0.092 | 0.467 / +0.357 | 0.090 / +0.053 | +0.028 +- 0.011 / -0.023 +- 0.013 |

(b12 against b: the turn-test loss of b is the photometric smear length 0.8 px, not eps / t0.)

**Rate test** (`out/jobs/sr_tt_<tag>.txt`; deg/min, S = sunlit, exposures below 0.1 ms; paired against a, clip by clip):

| | S (20) | L (3) | D (4) | N (8) | B (8) |
|---|---|---|---|---|---|
| a | +0.193 +- 0.071 | +0.178 | +0.155 | +0.068 | +0.055 |
| a, 2nd sample: paired | +0.012 +- 0.016 | -0.004 +- 0.013 | +0.002 +- 0.019 | +0.003 +- 0.017 | +0.018 +- 0.010 |
| b: value; paired | +0.168; -0.025 +- 0.040 | +0.225; +0.047 +- 0.031 | +0.139; -0.016 +- 0.033 | +0.072; +0.004 +- 0.020 | +0.062; +0.007 +- 0.012 |
| c | +0.159; -0.034 +- 0.038 | +0.200; +0.022 +- 0.013 | +0.113; -0.042 +- 0.030 | +0.038; -0.030 +- 0.018 | +0.058; +0.003 +- 0.009 |
| d | +0.168; -0.025 +- 0.040 | +0.214; +0.035 +- 0.046 | +0.091; -0.064 +- 0.022 | +0.062; -0.006 +- 0.024 | +0.041; -0.014 +- 0.008 |

**Full length** (`out/jobs/rt_full.list`, 1 thread per run; benchmark score `srif/score.sh`, `out/jobs/rt_score_<tag>.out`;
second samples `ROWCHUNKS=0`). Score / ATE (m); 5 s window error 1.07-1.13 % (R_12, 2_11) and 0.81-0.90 % (1_19,
1_20) in every configuration:

| | R_12_10cp | sequence_2_11 | sequence_1_19 | sequence_1_20 | mean score |
|---|---|---|---|---|---|
| a / a 2nd | 74.1 / 74.3; 0.756 / 0.750 | 60.5 / 62.9; 1.154 / 1.057 | 93.3 / 94.2; 0.266 / 0.263 | 59.3 / 58.9; 1.470 / 1.481 | 71.8 / 72.6 |
| b / b 2nd | 73.6 / 75.9; 0.719 / 0.644 | **79.5 / 86.4; 0.513 / 0.350** | 95.6 / 96.3; 0.232 / 0.216 | 60.0 / 59.5; 1.421 / 1.417 | **77.2 / 79.5** |
| c | 75.4; 0.688 | 85.1; 0.376 | 95.8; 0.238 | 60.6; 1.400 | 79.2 |
| d | 77.5; 0.613 | 81.3; 0.450 | 93.8; 0.252 | 60.6; 1.377 | 78.3 |

| b12 (fit's eps, t0; smear 1.2) | 73.3; 0.772 | 67.5; 0.862 | 95.0; 0.241 | 58.6; 1.507 | 73.6 |

Four more sunlit recordings of glasses A with control points, one sample each (`out/jobs/rt_chain6.sh`, scores
`rt_score6_*.out`), a against b, score / ATE (m) / 5 s error:

| | sequence_2_12 | sequence_3_17 | sequence_3_18 | R_13_15cp | mean score |
|---|---|---|---|---|---|
| a | 29.1 / 4.299 / 1.94 % | 71.7 / 1.079 / 1.33 % | 60.7 / 1.604 / 1.32 % | 77.4 / 0.840 / 0.95 % | 59.7 |
| b | **47.5 / 2.291** / 1.89 % | 71.3 / 0.873 / 1.35 % | **82.0 / 0.597** / 1.28 % | 81.5 / 0.636 / 0.95 % | **70.6** |

Over the eight recordings b raises the score on six (by +1 to +24), leaves R_12_10cp and sequence_3_17 within their
spread, and lowers the ATE on all eight (by 4-63 %); the 5 s window error moves by -0.05..+0.02 %. The spread of the
full-length score between rounding samples of one configuration is up to 2.4 on these recordings (sequence_2_11:
60.5-70.6 over seven configurations that differ only by rounding), far below the gains on sequence_2_11, 2_12 and
3_18. b12 (the fit's eps and t0 with the smear length in use) scores like a (73.6): **the full-length gain comes
from the photometric smear length 0.8 px** (`PLSSMEARP`), the same parameter that costs the turn test.

**Reading.** The two judges disagree, and both disagreements come from the photometric smear length.
- *Turn test* (41 s clips around turns): the values in use are better on the sunlit clips of glasses A: b, c, d leave
  the clips' heading change more negative (signed -0.04 to -0.05 deg, the sign of an under-corrected row skew) and
  raise their mean error by 0.05-0.07 deg (2-3.5 standard errors; the rounding of a is 0.008). b12 (b's eps and t0 with
  smear 1.2 px) equals a: the loss is the smear length 0.8, i.e. a weaker correction in fast turns. Night clips and
  glasses B do not move.
- *Rate test* (60 s windows without net rotation): nothing distinguishable (-0.025..-0.034 +- 0.04 deg/min on the
  sunlit stratum); the positive residual rate of about +0.2 deg/min stays in every class.
- *Full length* (benchmark score, eight recordings): b is much better (+5.4 / +7.7 on the four of 14.7 in two
  samples, +10.9 on four more), again from the smear length (b12 = a).
[reading] With the smear length in use, the correction is right for the heading change across the fast turns of the
clips and too strong for everything else (14.4 measured it too strong above 0.1 ms and in fast motion for the
photometric points); over a whole recording "everything else" dominates. The turn test weighs exactly the fast turns.
The corner tracks (`PLSSMEAR=5`, never measured) may carry part of the turn signal.

**Recommendation** [reading]: change the photometric smear length, and take the physical values with it:
`PLST0=0.35 PLST01=0.35 PLSEPS=89 PLSEPS1=89 PLSSMEARP=0.8` in `srif/profiles/aria.env` (PLSROW stays 19.0, the
documented value; `PLSSMEAR=5` stays), **after** two checks I did not run: a second rounding sample on the four
recordings of the second table, and the benchmark's other recordings (the full-length gain rests on eight recordings,
three of them carrying most of it). It costs +0.05 deg on the sunlit turn-test clips; it gains 5-11 points of mean
score and 4-63 % of ATE at full length. If the turn test must not get worse, a middle smear length (1.0) is the
obvious next run.


## 15. Time offsets of the inertial sensors: meaning, sign, checks (2026-11-25)

Scripts `out/jobs/rt_imu_*.py`, outputs `rt_imu_gyro.out` (+ `rt_imu_gyro_R_02_easy.out`), `rt_imu_camtd.out`,
`rt_imu_vrsconf.out`; downloaded documents in `out/jobs/rt_dl/` (text only).
Marks: **[doc]** documented (source named), **[measured]**, **[reading]** my interpretation.

### 15.1 Conclusions

1. **The factory gyro offsets are right as instantaneous times: the sample stamped s is the rate at s - dt.**
   That is our converter's convention (`tools/lamaria_vrs.py`, `lamaria_imu1.py`) with the trapezoid / midpoint
   integration of the estimator: nothing to change for the gyros. [measured, 15.3 a] imu-right against imu-left
   (rates rotated into one frame, factory offsets applied our way) agree to **+0.00 +- 0.02 ms** on seven
   recordings of both devices (per recording -0.02..+0.03 ms at 10 Hz). A per-IMU half sample (0.50 ms against
   0.63 / 0.62 ms) would show +0.13 / +0.12 ms there.
2. **The documented formula of Aria ("a(t) = a~(t + dt + 0.5 Delta_t)") does not describe the factory values as
   delivered** (item 1). [reading] The formula's "internal implementation choice" is an integration with a
   zero-order hold over the interval ending at the sample; with that hold the offset to use is dt - 0.5 Delta_t.
3. **The camera-gyro offset of +0.4..0.75 ms at long exposures (section 3, `imu_integration.md` 3.4) was an artefact
   of the offline scripts, not a property of the device.** [measured, 15.3 c] The scripts `ex_tdexpo*.py`,
   `ex_tdband.py`, `pl_tdband.py` (and `rt_tdband.py`, which copied them) integrate the gyroscope with a left-rectangle
   cumulative sum (`cs = cumsum(w[:-1] dt)`: sample k held over [t_k, t_k+1]), which reads the rate half a sample
   late: td comes out larger by 0.47 ms (imu-right) / 0.60 ms (imu-left). With the trapezoid the offset at 0.5-14 ms
   exposure is **-0.15 .. +0.24 ms** (sequence_2_11 +0.09 / +0.07, R_12_10cp +0.24, sequence_3_17 -0.15 / -0.09),
   which is what the filter's `td` state (0.00-0.03 ms on R_02, R_03, R_04, 4_11) found.
   This explains the "half a millisecond off at normal exposure, not explained" of `imu_integration.md` 3.4.
   Everything in sections 3, 9 and 14 that uses differences between exposure classes or row bands is unaffected (the
   bias is the same constant for all); the absolute values of the table of section 3 are 0.47 ms too high.
4. **The factory accelerometer offsets are off against the gyroscope**, by a device-specific amount. [measured,
   15.3 b] Device A: the accelerometers must be read 0.37 ms (imu-right; 0.33-0.40 over 5 recordings) / 0.32 ms
   (imu-left) later than the factory offset puts them; device B: 0.18 ms (imu-right) / 0.21 ms (imu-left) earlier.
   With this the accelerometer-to-gyro delay is the same on both devices, as two copies of a chip should have:
   BMI085 accelerometer 1.39 (A) / 1.28 ms (B) less delayed than its gyro, BMI263 0.82 / 0.81 ms. The filter's and
   the batch's `ta` found the same (-0.43 / -0.17..-0.53 ms on A, +0.10..+0.15 on B, `imu_integration.md` 3.4).
5. **The sign is right**: t_true = stamp - offset. [doc] projectaria_tools `CameraCalibration.h`:
   "correctedCaptureTime = captureTimestampNs - TimeOffsetSecDeviceCamera"; "Device timestamping": the IMU data-ready
   signal is stamped by the MCU, "those timestamps correspond to a time point after the instant for which the
   measurement is valid"; the formula of "Temporal alignment" has the true value at t found in the samples at
   t + dt (+ 0.5 Delta_t). [measured] the gyro-gyro test fixes the sign of the difference (2.28 ms) to 0.02 ms.

**Values to use** (ms; t = stamp - value; A = device of R_xx, sequence_2/3/4; B = sequence_1_19, 1_20):

| | integrator with instantaneous samples (ours: trapezoid / midpoint of the interpolated signal) | zero-order hold over the interval ending at the sample (VI-BA, RC) |
|---|---|---|
| imu-right gyro, A / B | 4.146 / 4.083 (factory) | 3.647 / 3.584 (factory - 0.499) |
| imu-right accel, A / B | 2.755 / 2.802 (factory 3.121 / 2.626) | 2.256 / 2.303 |
| imu-left gyro, A / B | 1.865 / 1.786 (factory) | 1.235 / 1.166 (factory - 0.630 / 0.620) |
| imu-left accel, A / B | 1.047 / 0.981 (factory 1.371 / 0.769) | 0.417 / 0.361 |
| SLAM cameras | 0 (stamp = centre of exposure; the parasitic-light delay of sections 9 / 14 per row on top) | 0 |

(Half periods: imu-right 0.499 ms (998.4 Hz measured), imu-left 0.630 ms on A (793.9 Hz), 0.620 ms on B (805.9 Hz).
Accelerometer corrections: means over the recordings of 15.3 b, scatter 0.02-0.04 ms.) For VI-BA: its hold on the
factory values reads the inertial series half a sample early; `imu_integration.md` 3.4 already converted the batch's
offsets with `dt - dt_factory + 0.5 period`, which is this statement. In our estimator the accelerometer
correction is a shift of the accelerometer only (`ta` = -0.37 ms on A, +0.18 ms on B in the converter's reading),
not of the gyro.

**For the VI-BA session** (zero-order hold over the interval ending at the sample; `TimeOffsetSec` values to give it,
ms, t = stamp - value):

| device | imu-right gyro | imu-right accel | imu-left gyro | imu-left accel |
|---|---|---|---|---|
| A (R_xx, sequence_2/3/4) | 3.647 (4.146 - 0.499) | 2.256 (2.755 - 0.499) | 1.235 (1.865 - 0.630) | 0.417 (1.047 - 0.630) |
| B (sequence_1_19, 1_20) | 3.584 (4.083 - 0.499) | 2.303 (2.802 - 0.499) | 1.166 (1.786 - 0.620) | 0.361 (0.981 - 0.620) |

(gyro: factory minus half a period; accelerometer: the corrected instantaneous value of 15.3 b minus half a period.
Equivalently, keep the factory gyro values and move every sample half a period later.)

### 15.2 What the documents say

- **Sensors** [doc, `.vrs` stream configurations, `rt_imu_vrsconf.out`]: imu-right `sensor_model BMI085`,
  `nominal_rate 1000`; imu-left `sensor_model BMI263`, `nominal_rate 800` (measured 794 Hz on A, 806 Hz on B: the
  chip's own oscillator). The Aria paper (arXiv 2308.13561 v1) gives 800 Hz, 4 g, 500 deg/s (left) and 1000 Hz, 8 g,
  1000 deg/s (right), "We intentionally chose different IMU models", without part numbers. imu-right's stamps jitter
  (periods 0.951 / 0.998 / 1.046 ms, sd 30 us), imu-left's do not (sd < 1 us). No accelerometer value repeats in
  either converted stream.
- **Timestamping** [doc, projectaria_tools "Device timestamping", saved `rt_dl/aria_device_timestamping.txt`]: IMUs
  "in free-running mode. We timestamp their data-ready signal on the MCU. Because of on-chip signal processing
  operations, those timestamps correspond to a time point after the instant for which the measurement is valid."
- **Offsets** [doc, "Temporal alignment of sensor data", `rt_dl/aria_temporal_alignment.txt`]: SLAM cameras are the
  reference (dt = 0); "For IMUs, the time offset is estimated in the factory by our camera-imu calibration process and
  is so that the following relation approximately holds: a^(t) = a~(t + dt_Accel + 0.5 Delta_t) ... Delta_t is the
  sampling period ... a~ is a temporal interpolation of the compensated IMU sample time series. Note the appearance
  of 0.5 Delta_t in previous equation, which stems from internal implementation choice. The same relation exists for
  the gyrometer." Magnetometer: about +5 ms.
- **Source** [doc, projectaria_tools on GitHub]: the offsets are only read, stored and returned
  (`SensorCalibrationJson.cpp`, `ImuMagnetometerCalibration.h`: "Time offset from gyroscope to reference"); no code in
  the repository applies the IMU offsets.
- **Datasheets** [not verified]: the BMI085 / BMI263 configuration Aria uses (output data rate per sensor, filter
  bandwidth / oversampling mode) is not in the `.vrs`; I did not read the Bosch datasheets for group delays. The
  measured differences (accelerometer 1.3 ms / 0.8 ms ahead of the gyro) are consistent with a narrower gyro filter
  ([reading]; `imu_integration.md` section 4 assumed the BMI085's 116 Hz gyro filter at 1 kHz).

### 15.3 The checks (estimator-independent)

(a) **Gyro against gyro** (`rt_imu_gyro.py`): both converted streams on a 1 kHz grid (linear interpolation),
imu-left's rate rotated into imu-right's frame (`imu1/extr.txt`), zero-phase low-pass, fit of the shift tau in
w_r(t) = w_l(t + tau) + bias per 30 s; bootstrap over the 30 s blocks. tau, ms (predicted: 0 if the factory values
are instantaneous times, +0.13 (A) / +0.12 (B) with the documented per-IMU half sample):

| recording | low-pass 5 Hz | 10 Hz | cross-spectrum phase 0.5-3 / 3-8 / 8-15 / 15-30 Hz |
|---|---|---|---|
| R_02_easy (A) | -0.007 +- 0.007 | -0.004 +- 0.017 | -0.010 / -0.006 / -0.026 / -0.117 |
| R_12_10cp (A) | -0.011 +- 0.005 | -0.009 +- 0.004 | (in `rt_imu_gyro.out`) |
| R_05_medium (A) | -0.026 +- 0.005 | -0.018 +- 0.006 | -0.037 / -0.016 / -0.015 / -0.054 |
| sequence_4_11 (A) | +0.053 +- 0.006 | +0.031 +- 0.004 | +0.070 / -0.005 / -0.023 / +0.037 |
| sequence_2_11 (A) | +0.028 +- 0.004 | +0.020 +- 0.003 | +0.032 / -0.002 / -0.020 / .. |
| sequence_1_19 (B) | -0.022 +- 0.014 | -0.003 +- 0.008 | -0.060 / +0.026 / +0.062 / +0.034 |
| sequence_1_20 (B) | -0.022 +- 0.011 | -0.008 +- 0.006 | -0.048 / +0.021 / +0.061 / -0.031 |

The resolution (0.003-0.017 ms per recording, spread between recordings 0.02 ms) is ten times finer than the
0.12-0.13 ms to be told apart. Above 15 Hz the two gyros' delays differ by up to 0.1-0.2 ms (different on-chip
filters; R_02: -0.12 at 15-30 Hz, -0.18 at 30-60 Hz): the factory offsets match the low frequencies, where head
motion is.

(b) **Accelerometer against gyroscope** (`rt_imu_gyro.py` b1): the difference of the two accelerometers (rotated into
one frame) is alpha x (p_r - p_l) + w x (w x (p_r - p_l)) with the 0.13 m lever arm of `imu1/extr.txt` (gravity and
linear acceleration cancel). Fit of a shift of each accelerometer and of the gyro-predicted term (only differences
are determined: a common shift of all three is invisible). Check: shifting both accelerometers by +0.5 ms in the data
(`RT_INJECT_MS=0.5`) moves the result by +0.51 ms (R_02). Accelerometer minus gyro, ms (negative: the accelerometer
must be read later than the factory offset puts it), low-pass 10 / 20 Hz:

| recording | imu-right accel | imu-left accel |
|---|---|---|
| R_02_easy (A) | -0.356 / -0.365 | -0.335 / -0.335 |
| R_12_10cp (A) | -0.362 / -0.374 | -0.314 / -0.322 |
| R_05_medium (A) | -0.369 / -0.378 | -0.336 / -0.341 |
| sequence_4_11 (A) | -0.333 / -0.390 | -0.300 / -0.335 |
| sequence_2_11 (A) | -0.333 / -0.397 | -0.289 / -0.335 |
| sequence_1_19 (B) | +0.207 / +0.166 | +0.202 / +0.229 |
| sequence_1_20 (B) | +0.174 / +0.156 | +0.183 / +0.236 |

(bootstrap sd 0.002-0.065 ms.) Means: A -0.366 / -0.324, B +0.176 / +0.212.

(c) **Camera against gyroscope, by IMU and integration rule** (`rt_imu_camtd.py`, on the band rotations of
`rt_tdband.py`, all bands pooled; one td per exposure class, a gyro bias per 30 s and band):

| | 0-0.1 ms | 0.1-0.5 ms | 0.5-2 ms | 2-14 ms |
|---|---|---|---|---|
| sequence_2_11 right cam: imu-right rectangle / trapezoid | +1.89 / +1.44 | +0.89 / +0.42 | +0.55 / +0.09 | +0.54 / +0.07 |
| same, imu-left rectangle / trapezoid | +2.02 / +1.45 | +1.04 / +0.44 | +0.68 / +0.08 | +0.71 / +0.12 |
| R_12_10cp right cam: imu-right rect. / trap. | +1.93 / +1.46 | +0.71 / +0.25 | +0.72 / +0.24 | |
| same, imu-left | +2.03 / +1.45 | +0.87 / +0.27 | +0.86 / +0.24 | |
| sequence_3_17 left cam: imu-right rect. / trap. | +1.24 / +0.76 | +0.52 / +0.04 | +0.31 / -0.15 | +0.40 / -0.09 |
| same, imu-left | +1.39 / +0.79 | +0.68 / +0.07 | +0.43 / -0.15 | +0.54 / -0.07 |

(ms, sd 0.03-0.16.) Rectangle minus trapezoid: +0.445..+0.490 (imu-right; half period 0.50), +0.569..+0.612
(imu-left; 0.63). Trapezoid, imu-left minus imu-right: -0.02..+0.05 ms. The discriminating test asked for (does the
camera-gyro offset differ by 0.13 ms between the IMUs?) is the comparison of (a) with the camera as a common
reference: same answer at lower resolution (no difference beyond 0.05 ms).

### 15.4 The corrected accelerometer offsets in the estimator [measured]

Applied through the estimator's accelerometer time-offset input, not by rewriting data: `ta` as a calibration state
pinned at the correction (`out/jobs/rt_wrap.sh` `RTTA=1`: `CAL += ta`, `CALMEAN` with -0.366 ms on device A, +0.176 ms
on device B, prior 1e-7 s, no walk; the estimator then cuts the inertial segments from `raw/imu0/data.csv` with the
accelerometer read at its corrected time; final `ta` in the logs 0.176 ms on sequence_1_19, as set). e = this alone,
eb = this with the row-time fit b of 14.7, e0 = the same machinery with `ta` pinned at 0 (control: the cutting from
the raw samples alone). Baseline a = `PRP0` (14.7).

| | turn test all (28) | A day: abs / signed, paired against a | A night: paired abs | B: paired abs | rate test S / N / B, paired against a (deg/min) |
|---|---|---|---|---|---|
| e0 (control) | 0.186 | -0.000 +- 0.004 / -0.001 +- 0.004 | +0.010 +- 0.004 | +0.001 +- 0.005 | +0.009 +- 0.023 / +0.004 +- 0.024 / +0.017 +- 0.005 |
| e | 0.195 | +0.006 +- 0.016 / -0.011 +- 0.015 | **+0.055 +- 0.017** | +0.003 +- 0.005 | -0.010 +- 0.010 (19: sequence_3_18 s1 ran away) / +0.007 +- 0.023 / +0.004 +- 0.006 |
| eb | 0.199 (27) | +0.044 +- 0.017 / -0.039 +- 0.020 (15) | +0.013 +- 0.015 | -0.003 +- 0.005 | -0.031 +- 0.038 / -0.000 +- 0.021 / -0.007 +- 0.008 |

Full length (score; ATE m), as 14.7: e: R_12_10cp 71.6 (0.837), sequence_2_11 62.8 (1.053), sequence_1_19 92.0
(0.304), sequence_1_20 60.2 (1.415), mean 71.6 (a: 71.8 / 72.6); eb / eb 2nd: 73.0 / 77.0, 84.4 / 84.2, 96.9 / 96.7,
61.0 / 62.1, mean 78.8 / 80.0 (b: 77.2 / 79.5). The accelerometer offsets add nothing at full length either.

**Reading.** The corrected accelerometer offsets change nothing distinguishable on glasses B and on the sunlit clips,
make the four night clips worse (+0.055 +- 0.017 deg, against +0.010 for the control) and lose one fragile rate-test
clip (the same clip the half-sample shift `Tp` lost, `preintegration.md`). eb behaves as b. **Recommendation:** do not
add `ta` to the default; the offsets stay a finding for a batch adjuster (and for VI-BA's table above), where the
accelerometer timing is not absorbed by the filter's bias and velocity states. [reading] At 0.37 ms the timing error
of the accelerometer is 0.37 ms x jerk (10-25 m/s^3 walking: 4-9 mm/s^2), below the accelerometer noise of one
interval; that the filter does not profit is plausible.

### 15.5 Not determined

- Why Aria's formula carries the +0.5 Delta_t: by the data it does not belong to the factory values (15.1 item 1);
  I found no statement of what the page describes. [reading]
- The filter configuration of the two IMUs (output data rate, bandwidth); the group delays were not taken from the
  Bosch datasheets.
- What is left of the camera-gyro offset at long exposures after the trapezoid (-0.15..+0.24 ms between recordings)
  is not explained; part of it is the parasitic light (0.1-0.2 ms at 1 ms exposure in the bottom rows, section 14),
  part the scatter of the method (0.04-0.16 ms).
