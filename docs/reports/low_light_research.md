# Low light and motion blur: research, and a design for a sporadic matcher thread (2026-11-26)

Research only: no estimator run, no build. Sources: the literature (web, links in section 8), our reports and logs,
the loop-closure session's files (read only). Marks: **[documented]** = stated by the source named (when I had only
an abstract or a search summary I say so); **[measured]** = computed by us, with the file; **[reading]** = my
interpretation; **[not determined]** = flagged, not guessed. Files of this study: `out/jobs/llr_*`
(`llr_status.txt`, `llr_sift.py` / `llr_sift.out`, `llr_dl/` = downloaded papers, text only).

## Focused check (added later the same day): LoMa on night pairs of the kind the thread would make

One experiment, asked for by the user before anything else is decided. No estimator run, nothing built; LoMa-B run
with the loop-closure session's binary and models (read only), features and matches under `out/jobs/llr_loma/`.

**Conclusion: viable at night.** [measured] On both night training recordings LoMa gives hundreds of
correspondences that agree with the reference geometry between a frame and the frames 2, 5 and 10 s earlier, and
more than a thousand when the wearer has turned away and come back. That is about half of what it gives by day,
16 to 60 times what SLAM Dunk's SIFT tracks hold at the same lags at night, and nearly all of it is information
the filter no longer has (it still tracks 8 % of its points after 2 s, 2 % after 5 s, none at a return). The
precision is ~1.0-1.2 px of transverse residual per match at night (0.75 px by day), about 0.8 px per key point:
3-4 times coarser than a photometric observation. Random pairs 30 s apart give almost nothing at night. What the
check does not show: that these correspondences improve the trajectory.

Median reference inliers per rig pair, summed over the four camera combinations (in brackets: share of the rig
pairs with at least 20):

| pair | rotation, baseline (medians) | sequence_4_11 night | sequence_4_10 night | sequence_2_11 day | SIFT tracks common to the two times (4_11 / 4_10 / 2_11) | filter points of the first time still observed at the second (4_11 night / 2_11 day) |
|---|---|---:|---:|---:|---:|---:|
| 2 s earlier | 39-51 deg, 1.8-2.1 m | 946 (100 %) | 718 (98 %) | 1330 (100 %) | 58 / 42 / 169 | 8.0 % / 19.8 % |
| 5 s | 73-77 deg, 3.8-4.5 m | 374 (88 %) | 362 (90 %) | 815 (95 %) | 13 / 11 / 67 | 2.1 % / 6.2 % |
| 10 s | 80 deg, 7.7-7.9 m | 126 (78 %) | 169 (81 %) | 350 (91 %) | 2 / 3 / 38 | 0.4 % / 1.0 % |
| 30 s | 94-96 deg, 17-18 m | 4 (31 %) | 3 (30 %) | 48 (63 %) | 0 / 0 / 2 | 0 % / 0 % |
| return after a turn (gap 3-40 s, median 13 s) | 14 deg, 0.3-0.4 m | 1346 (100 %; least 413) | 1252 (100 %; least 167) | 2455 (100 %) | 14 / 2 / 119 | 0 % / 0.9 % |
| pairs evaluated | | 74 per lag, 40 returns | 93 per lag, 40 returns | 78 per lag, 40 returns | | |

Further numbers [measured, `out/jobs/llr_loma/<seq>_eval.txt`, `summary_breakdown.txt`, `<seq>/eval_pairs.csv`]:

- **Raw matches and inlier share**: at 2 s, 1430 matches per rig pair on 4_11, of which 66 % are inliers (4_10:
  1263, 57 %; day: 1732, 77 %). Share of the inliers within 1.5 px: 71 % and 65 % at night, 82 % by day.
- **Precision**: robust sigma of the transverse residual (distance from the epipolar plane, in px at 241.6 px/rad)
  against the reference poses 1.23-1.31 px on 4_11, 1.29-1.46 px on 4_10, 0.80-1.24 px by day; after a 5-parameter
  correction of each pair's relative pose 1.01-1.07, 1.13-1.26 and 0.66-0.98 px (0.75-0.79 px by day at 2-10 s).
  The residual holds the error of both key points: per key point about 0.7-0.9 px at night, 0.5-0.6 px by day.
  Our photometric observations: 0.21-0.37 px at night [measured, `low_light.md`].
- **Stereo at the same time** (left against right, factory extrinsics): median 310 and 261 inliers at night (382 by
  day); 99 % and 97 % of the night stereo pairs have at least 20. Our front end gets a stereo depth for 4 % of its
  new points at night.
- **Blur** (expected smear of the more smeared frame, lags 2-10 s): median inliers 685 / 414 / 448 / 173 on 4_11
  and 600 / 552 / 296 / 276 on 4_10 for < 1 / 1-2 / 2-4 / > 4 px; at least 20 inliers in 100 / 91 / 88 / 84 % and
  95 / 92 / 88 / 88 % of the pairs. Blur costs a factor 2-4, it does not stop the matching. (Blur and the rotation
  between the frames go together; not separated.)
- **Rotation between the rigs**: at 2 s, 1160-1232 inliers below 30 deg, 352-556 at 60-120 deg, 223-368 above
  120 deg: the four camera combinations keep a pair alive when the head has turned. At 30 s and below 30 deg: 20
  and 80 at night, 114 by day (8-12 pairs).
- **Are they new to the filter?** Of LoMa's inlier key points 5-7 % lie within 3 px of a point the filter observes
  in that frame (2.6 % would by chance), and of those the filter still observes 24 % after 2 s, 15 % after 5 s,
  2 % after 10 s, none at 30 s or at a return. So more than 98 % of the inliers at 2 s, and more beyond, are
  correspondences the filter does not hold. In counts: the filter keeps ~45 of its 564 points over 2 s and ~12 over
  5 s; LoMa links 946 and 374. (Filter = the observation log of the D run, `out/s4_diag/*.plslog`; K adds about 2
  keyrig re-acquisitions per frame.)
- **Cost as run** (the CLI, extraction on TensorRT with a copy of the engine cache, matcher on its default CUDA
  path, GPU shared with another process part of the time): 2382 images in 375 s = 0.157 s per image and 5591 pairs
  in 354 s = 63 ms per pair, model loading, PNG decoding and file I/O included. The loop-closure session's cache
  directory was not written (checked by its time stamps).

How it was done [`out/jobs/llr_plan.py`, `llr_loma.sh`, `llr_eval.py`, `llr_sum.py`]:

- Frames on a 0.5 s grid of the left camera. A query every 15 s, paired with the frames 2, 5, 10 and 30 s earlier,
  whatever the motion in between. Return pairs: the rig back within 2 m and 20 deg after having turned away by more
  than 120 deg, 3-40 s apart, found on the SLAM Dunk batch trajectory (up to 40 per recording). Both cameras, all
  four camera combinations, 2048 key points per image. Day recording: sequence_2_11 instead of 1_20, because it is
  the same pair of glasses as 4_11 and has the filter's observation log.
- Reference geometry: SLAM Dunk batch poses of imu-right at the exact image times, factory calibration from the
  `.vrs`. A match is an inlier when the ray seen in the later image is within 3 px of the segment the earlier ray
  maps to for depths from 0.3 m to infinity. This holds also without baseline. It is not RANSAC self-consistency.
- SIFT: the number of SLAM Dunk track identifiers (`tracks_ba.bin`) present at the key frames nearest to the two
  times (within 0.6 s).

Limits of the check [reading]:

- The inlier test is nearly one-dimensional: a wrong match along the epipolar segment passes. A random match
  passes with ~0.5 % probability, so chance explains less than ten of the hundreds, but about one of the 3-4
  inliers at 30 s. No depth check was made (the stereo matches would allow one).
- The reference is the SLAM Dunk batch, itself built from SIFT at night; the residual against it is 0.2 px larger
  than after the per-pair correction, so its relative poses are good at this level.
- The SIFT comparison is not like for like: SLAM Dunk's tracks are verified over at least three views, come from 900
  features per image and are matched at its own key-frame lags; LoMa's counts are pairwise inliers from 2048 key
  points over four camera combinations. The ratio at 2 s (16) overstates; at 5 s and beyond and at returns the gap
  is too large to come from that.
- Two night recordings of one pair of glasses; none of the darker test recordings (4_3 is the darkest).
- The return pairs were chosen with the batch trajectory; a thread would choose them with the filter's poses.
- Not measured: the effect on the trajectory. That is the oracle test or the thread.

What it changes in the ranking below [reading]: item 2 should start with LoMa, not RootSIFT (at night SIFT's tracks
hold 2-14 common points where LoMa has 126-1346); the oracle of item 1 should be fed with LoMa matches made this
way and not with SLAM Dunk's SIFT tracks, which would understate the ceiling at night; the 30 s gate is not where
the night yield is. The sigma to give such observations is ~0.8-1 px per axis, not 1-1.5. Sections 1 to 9 below
hold the study (LoMa timings: sections 6.1, 6.6).

## Plan (2026-11-27)

The detailed plan asked for after the Focused check is a separate file, `report/low_light_plan.md` (it is long).
Nothing was run for it. In short [reading]:

- **1.0, before any code**: evaluate the matches of the Focused check against our own causal trajectory instead of
  the SLAM Dunk batch (one script, half a day). If the pairs fit the filter's relative poses as well as they fit
  the reference, they carry no correction and steps 1-2 stop.
- **1 Oracle**: the observation-log replay cannot carry it (a correspondence is two observations seconds apart,
  mostly in one camera each; such a point dies with its first frame). The oracle therefore builds the filter side of
  the thread and feeds it from a match file made offline with a causal schedule: query rigs every 2.5 s forced to
  become keyrigs ("matcher rigs", 6 dense columns), points anchored in the older rig from its pixel (depth from the
  rig's stereo match where there is one), the observation attached to the query frame 4 frames after its image
  while it is still in the raw window, gates against the filter's prediction. Go for step 2: +3 points or more on
  the mean of the four night training runs, path error not worse on 4 of the 5 dark test recordings, no daytime
  loss.
- **2 Thread**: a resident LoMa process, a client thread in the filter, delivery at a fixed frame offset (waiting
  in off-line runs, dropping in live ones). The persistent keyframe is the previous query rig; the eligible
  historical frames are the former query rigs the keyrig rule kept, so features are always there.
- **3 Weights**: W0 check on logs that the alignment's gradient matrix predicts the residuals; W1 information
  weights (core_night's directional whitening already represents any 2 x 2 weight); W2 noise test in place of the
  fixed 0.75; W3 admission. Each gated by the previous.
- **4 Blur**: B1 references by predicted blur; B2 cross-blur alignment; B3 whatever blur term is left after W1 + B2.

Two facts found on the way that change the picture and were in no report:

- **The stopped night-fix agent's last runs are on disk, finished, some of them scored** [measured, files below].
  On the first 3000 frames of sequence_4_11 the noise-aware correlation threshold (`NTZN=0.2`) **diverged from the
  start** (2.5 m/s at frame 200, 172 m/s at frame 2800). The 3 x 3 median filter (`NTMED=1`) cut the correlation
  losses by 83 % and tripled the stereo depths at creation, and at full length it **scores 71.9 / 73.6 on
  sequence_4_11 against 79.8 / 83.0** for the default. Section 3.
- **The filter runs at 10 Hz on these recordings** [measured: 11 268 frames for 1127 s in
  `out/srif/sequence_4_11_S4K.log`; the cameras record 22 541 images], at 57.7 ms per frame (4 threads). The brief
  for this study said 20 Hz and ~50 ms. A point life of "3 frames" is 0.3 s. The designs below use 10 Hz.

## 1. Conclusions: what to try, ranked

Starting point [measured, `report/low_light.md`, `nt_status.txt`]: with the default K and the start fix `RESTPH` the
night training recordings score 85.0 / 81.4 (4_10 / 4_11), the level of K's daylight training scores; SLAM Dunk
batch has 90.6 / 93.6. The front-end statistics at night are bad (point life 0.3 s, 61 % of the losses to the
correlation test), but **four attempts to keep more photometric observations made the estimate worse or no
better**: threshold 0.65 at high gain (-4 points), noise-aware threshold (diverged, 300 s, 1 sample), median filter
(-9 points on 4_11, 2 samples), 7 x 7 patches (neutral on 300 s). What did help at night was a different kind of
information: re-observing points after seconds from the keyrigs (55 -> 83). [reading] The night is not limited by
the number of short photometric tracks; the remaining gap to the batch (6-12 points) is the gap we have by day too,
and the batch closes it with long descriptor tracks. The ranking follows from that.

1. **Oracle test of long-range correspondences with SLAM Dunk's SIFT tracks, before building anything.**
   SLAM Dunk's key-frame SIFT stage works at night on our recordings [measured here, `llr_sift.out`]: 88-111
   observations per image (244-305 by day), track span median 3.2 s, 32-38 % of the tracks longer than 5 s, 17-19 %
   longer than 10 s. Those files are on disk for every set-4 recording. Feeding them to the filter as a third kind
   of observation (kind 2 of the observation input, `WMAP`), cut to causal lags and with ~1 px sigma, measures the
   ceiling of the sporadic-matcher idea with a conversion script and no front-end code. Expected gain: unknown; it
   is what decides item 2. Cost: one script, ~12 runs. Risk: low (it is a measurement). Section 6.7.
2. **The sporadic matcher thread (the user's idea), entering as point observations hosted in retained rigs.**
   Design in section 6. Matched points are anchored in an older retained rig (a keyrig or a "pending query rig")
   and each match is an ordinary observation factor on (older rig pose, newer rig pose, point, calibration): the
   path the keyrigs already use. Not relative-pose factors: the loop-closure session's two-view and PnP poses are
   off by 2-7 deg against the reference [measured by that session], our filter drifts 0.02-0.15 deg per minute.
   First matcher (first version of this report): RootSIFT on the CPU, LoMa second because its night yield was
   unmeasured. **Revised by the Focused check: LoMa first**; at night it gives 16-60 times the correspondences of
   SLAM Dunk's SIFT tracks at 2-10 s, at ~0.1 s per image and 13-52 ms per pair. Expected gain: 0 to
   +8 points on the night training recordings (ceiling: the batch); by day the same mechanism applies. Cost: a
   retained-rig rule, an entry for delayed observations, anchoring from a pixel, the thread; with LoMa 2.2-3 GB of
   GPU memory. Risk: medium (false matches on repeated structure; linearization of delayed factors).
3. **Honest weights for the photometric observations, and only with them a noise-aware admission.** Every
   photometric observation is weighted as 0.3 px whatever its patch [reading of the code, `low_light.md` 5.5]. A
   5 x 5 patch with contrast below twice the noise has a position error that is larger and strongly anisotropic
   (Cramer-Rao: noise^2 x inverse of the patch's gradient matrix; section 3.1). The alignment already computes
   that 2 x 2 matrix and uses it only as a test; `core_night` v3 already carries 2 x 2 weights per observation.
   Use the matrix (with the measured noise, 5 in square-root units at gain 15) as the weight, replace the fixed
   0.75 by a test against the noise model, and admit low-contrast patches only then. Expected gain: uncertain
   (-2 to +3 points); it is the condition under which "rescue 46 % of the lost matches" can be tried without
   repeating the divergence. Cost: small (the hooks exist). Risk: medium; the three failures above say the
   admitted matches are dangerous.
4. **Blur: keep it cheap.** (a) The measured official scores of the blur weights do not separate from the sample
   spread when both training recordings are taken (isotropic fitted +1.4 points in the mean of four runs,
   directional fitted -3.6, directional physical +3.5 with one sample each; the default's own two samples differ by
   3 and 8 points). No variant is established. (b) The "uniform streak" covariance b^2/12 along the motion is a
   published model [documented: Wu et al. 2022, used for planning, not validated on tracking errors]; our
   surviving alignments have 17 times less [measured], because an alignment finds the centre of a symmetric
   smear. (c) What the literature does about blur in direct methods is to blur the reference rather than deblur
   the image (Jin et al. 2005; Mei and Reid 2008; Park et al. 2009/2012; MBA-VO 2021). For 5 x 5 patches with the
   kernel known from the gyroscope that is a few bilinear samples per pixel: affordable. Its ceiling is small:
   blur explains at most 22 % of the night's correlation losses [derived from the measured 19.5 % -> 30 %].
   Expected gain: 0 to +3 points. Risk: low. Section 4.
5. **Choose where templates and anchors are made by predicted blur.** The blur of a frame is known before the image
   is touched (gyroscope x exposure). A template made in a frame with 4 px of smear is a bad reference for every
   later frame. Do not create points, anchor keyrig points or pick query rigs for the matcher in frames above
   ~2 px when a sharper frame is within a few frames. [documented: frame selection by inertial blur length, Luan
   et al. 2024, with frame deletion and a deblurring network, which I do not propose.] Untested on our data.
   Expected gain: small; cost: small.
6. **Larger support by linear means at high gain: alignment and test on pyramid level 1.** A 2 x 2 average halves
   the noise per pixel; for structure coarser than 2 px the correlation of a correct match rises and the
   Cramer-Rao error falls (section 3.1). The 7 x 7 patch did not reduce the correlation losses at all [measured:
   349 750 against 344 047], as expected: the correlation depends on contrast / noise per pixel, not on the pixel
   count. Warning: the median filter is the same idea in a non-linear form and lost 9 points. Expected gain:
   unknown, could be negative. Try only together with item 3.

Not recommended, with the reason:

- **A lower or noise-aware correlation threshold alone**: measured three times (-4 points; divergence; and the
  blur-relaxed `NTZB` within the sample spread).
- **Median or other denoising before tracking**: measured -9 points on sequence_4_11 despite +29 % points tracked.
  The literature has one positive report with a learned denoiser on a feature-based system "under certain
  conditions" [documented, search summary only].
- **Learned low-light enhancement before tracking**: mixed in the one systematic study (helps ORB-SLAM3 on some
  sequences, breaks feature detection on others) [documented, search summary]; it cannot add signal, costs a GPU
  pass per frame, and a network that changes 5 x 5 patches differently in two frames breaks a photometric cost
  [reading].
- **Deblurring with gyroscope kernels**: published for feature detection [documented, abstract]; a deconvolution
  amplifies noise, and our night images have a mean / noise of 27 [reading]. Blurring the reference does the same
  job without it.
- **Census / bit-plane costs**: made for illumination change [documented]; we have a per-patch gain and offset
  already and no illumination steps at night [measured, `exposure.md` 2.5]. A binary comparison of pixels that
  differ by less than the noise is a coin toss [reading].
- **Relative-pose factors from the matcher** (section 6.3) and **the RGB camera at night** [measured,
  `rgb_camera.md`, `rg2_status.txt`].

How each would be tested: section 7.

## 2. What we already had, and what the stopped runs add

### 2.1 Summary of the measurements used [measured, sources named]

| fact | value | where |
|---|---|---|
| night image | exposure 14 ms, gain 15, mean / noise 27 (day 144), blur median 1.7 px, > 4 px on 14 % of frames | `low_light.md` 3 |
| noise | shot-noise dominated, 5 (3.4-6.0) in the front end's square-root units; speckles in ~1 % of patches | `nt_status.txt` |
| correlation test | 24.9 % of alignments fail at night, 4.3 % by day; 61 % of all point losses | `nt_status.txt`, `low_light.md` 5.3 |
| who fails | template contrast median 9.8 (pass: 24.9); contrast / noise < 2: 52 % of the losses | `nt_status.txt` |
| blur and the test | 19.5 % lost below 0.5 px of blur, 30 % above 4 px | `nt_status.txt` |
| residuals of survivors | 0.21 px -> 0.37 px (blur < 0.5 -> > 4 px); along / across the motion 0.50 / 0.31 px at 7 px | `low_light.md` 5.5, `nt_status.txt` |
| stereo depth at creation | 4.1 % of new points at night, 23.8 % by day; stereo searches "weak" 94 % at night | logs `sequence_4_11_S4K.log`, `sequence_1_20_S1k.log` |
| keyrigs at night | 23 438 points found again in 11 257 frames, mean gap 18 frames (1.8 s); 202 k observations of keyrig points (day, 1_20: 588 k) | same logs |
| time per frame | 57.7 ms at night (K, 4 threads), 49.8 ms by day, at 10 Hz | same logs |

### 2.2 The stopped runs [measured: `out/srif/sequence_4_11_NTz*.log`, `.run`; `out/jobs/nt/score/*.txt`; `out/jobs/nt/lZ1.list`]

First 3000 frames (300 s) of sequence_4_11, binary `nt_bin/v4`, one sample each; errors are the run's own summary
against its reference:

| setup | tracked / frame | lost / frame | correlation losses to frame 2800 | stereo at creation | gated | error 5 s | ATE |
|---|---:|---:|---:|---:|---:|---:|---:|
| default (NTz0) | 337 | 174 | 344 047 | 4.9 % | 13.9 % | 0.092 m | 0.207 m |
| noise-aware threshold `NTZN=0.2` | 220 | 281 | 343 544 | 6.0 % | 17.1 % | 352 m | diverged |
| 2 worst pixels dropped `NTZDROP=2` | 355 | 156 | 277 295 | 5.2 % | 15.3 % | 0.095 m | 0.223 m |
| 3 x 3 median `NTMED=1` | 423 | 89 | 59 051 | 16.5 % | 17.9 % | 0.086 m | 0.210 m |
| 7 x 7 patch `PHR=3` | 339 | 174 | 349 750 | 4.8 % | 11.9 % | 0.093 m | 0.195 m |

Full length, official score (the files hold more than `nt_status.txt` reports):

| | sequence_4_11 | sequence_4_10 |
|---|---|---|
| default K | 79.8 / 83.0 | 81.1 / 89.0 |
| isotropic fitted blur weight (NTB, NTB2) | 88.3 / 86.5 | 82.1 / 81.4 |
| + blur-relaxed threshold (NTBZ) | 86.8 | 83.2 |
| directional fitted (NTD, NTD2) | 75.2 / 74.0 | 87.4 / 81.9 |
| directional physical (NTDp) | 84.4 | 89.1 |
| `REACQ=2` instead of keyrigs (NTR, NTR2) | 70.3 / 70.9 | 88.6 |
| 3 x 3 median (NTM, NTM2) | 71.9 / 73.6 | trajectories on disk, not scored |

[reading]
- The mean over the four default runs is 83.2. Isotropic fitted: 84.6. Directional fitted: 79.6. Directional
  physical: 86.8 (two runs). The default's two samples differ by 3.2 and 7.9 points; three of the five variants
  (isotropic, blur-relaxed threshold, `REACQ=2`) gain on one recording and lose on the other. Nothing here is
  established; four runs per variant is the least that says anything.
- The median filter is the cleanest experiment on "more tracks": on the 300 s correlation losses -83 %, points
  tracked +26 % (+29 % at full length: 421 against 326 per frame), stereo depth at creation x 3.4, a third fewer
  keyframes, and at full length the score falls by 9 points. Why is [not determined].
  Candidates: the median moves corners and edges by fractions of a pixel differently in two frames; with the noise
  filtered the correlation test passes wrong matches too (gated share 13.9 -> 17.9 %); longer-lived points change
  the keyframe and host sequence the configuration was tuned on.
- The noise-aware threshold run diverged within the first 20 s, during the start phase. I read only the log;
  whether the cause is the admitted matches or a defect of the switch is [not determined]. Either way it is one
  more warning, not a result about the idea with proper weights.

## 3. Question 1: classical techniques for low light

### 3.1 Noise-aware costs, thresholds and weights

- **What the theory says** [documented: Robinson and Milanfar, "Fundamental performance limits in image
  registration", IEEE TIP 2004 (Cramer-Rao bound for translation under additive white noise; search summary and
  citing papers, the formula not re-read); the form below is the standard one and is my statement of it]. For a
  patch P with noise s per pixel, the position covariance of the best unbiased alignment is

      Cov = s^2 (sum over P of g g')^-1        (g = image gradient; x 2 when the template is as noisy as the image)

  [reading] For 25 pixels with contrast c spread over the patch (gradient ~ c / 2 per pixel) this gives ~0.4 s / c
  along the gradient: 0.2 px at c / s = 2 with a clean template, 0.28 px with a noisy one, and several pixels
  across the gradient for an edge-like patch. So the patches the correlation test removes today (c / s < 2) are
  not useless along their gradient, they are useless across it, and weighting them as an isotropic 0.3 px is wrong
  in both directions. This is the content of item 3.
- **The correlation of a correct match** [measured model of the night-fix agent, `core_night/src/photo/night.rs`]:
  rho = sqrt((1 - s^2/c_t^2)(1 - s^2/c_i^2)); 0.75 at c / s = 2 with noise on both patches. [reading] The fixed
  threshold is therefore a contrast-to-noise test in disguise. Two ways to move it honestly: test the residual
  against the noise (sum of squared differences / 2 s^2 against chi-square with 22 degrees of freedom), and reduce
  the noise of the template (below). A flat patch passes any noise test, so the weight must come from the
  gradient matrix, which gives a flat patch no weight.
- **What the reference systems do** (none has a noise-dependent threshold):
  - DSO (Engel, Koltun, Cremers, TPAMI 2018): photometric calibration, exposure time when known, affine brightness
    per frame, residual weight c^2 / (c^2 + |gradient|^2), Huber, 8-pixel pattern, candidate selection with a
    region-adaptive gradient threshold [documented; from my memory of the paper, not re-read today]. DM-VIO (von
    Stumberg and Cremers, RA-L 2022) keeps that front end; I found no night evaluation of it [not determined].
  - Basalt (Usenko et al., RA-L 2020): patch optical flow with a locally scaled intensity, pyramid,
    forward-backward check; no noise model [documented; from memory, and the same code is SLAM Dunk's VIO, which
    scores 26 on our night recordings, measured].
  - ROVIO (Bloesch et al., IROS 2015 / IJRR 2017): the patch intensity errors are the filter's innovation, so the
    weight of a patch follows from its gradients and one intensity noise [documented; from memory]. This is the
    published form of item 3.
  - OpenVINS: KLT, RANSAC, a fixed 1 px sigma, optional histogram equalization or CLAHE (`histogram_method`)
    [documented, its EuRoC configuration file read today]. VINS-Mono: `equalize: 1`, "if image is too dark or
    light, turn on equalize to find enough features" [documented, configuration file read today]. ORB-SLAM3:
    FAST with a fallback threshold; CLAHE in its TUM-VI examples [documented; from memory].
  - SLAM Dunk (code on disk): SIFT on key frames with contrast threshold 0.006 (`LC.md` A.2); an optional mode
    `dark_adapt` that uses 0.025 and falls to 0.006 when the image mean is below 35 (`image_features.py`); weights
    by SIFT scale; a re-fit of points whose views all have gain > 4 (`high_gain_refit.py`) [documented by its code;
    which of these are active in our runs beyond what `high-gain-refit.json` shows I did not trace].
- **Larger support, pyramid.** [reading, from the bound above] The correlation of a correct match depends on c / s
  per pixel, not on the patch size; a bigger patch only makes the correlation less variable, so with the same
  threshold nothing changes, which is what `PHR=3` measured. Averaging 2 x 2 (pyramid level 1) halves s and keeps c
  for structure coarser than 2 px: the 5 x 5 patch at level 1 then has twice the c / s and up to twice the
  accuracy in level-0 pixels (4 times the pixels). SIFT's key points at night come from the coarser octaves for the
  same reason [reading].
- **Template noise.** [reading] With a template averaged over the frames it was aligned in, its noise falls and
  the correct-match correlation at c / s = 2 rises from 0.75 to 0.87 (same formula with a clean template). Known as
  template update, with a known drift risk (Matthews, Ishikawa, Baker, "The template update problem", PAMI 2004;
  from memory). With a point life of 3 frames there is little to average; low priority.

### 3.2 Robust costs, census, gradients

- Park, Schoeps, Pollefeys, "Illumination change robustness in direct visual SLAM" (ICRA 2017): compares direct
  costs for odometry and loop closure under lighting change; a census-based cost is best on real images
  [documented, abstract only; its behaviour under image noise I could not read].
- Alismail, Kaess, Browning, Lucey, "Direct visual odometry in low light using binary descriptors" (RA-L 2017;
  arXiv 1604.00990): 8 binary channels per pixel (comparisons with the 3 x 3 neighbours) inside Lucas-Kanade,
  Gaussian pre-smoothing sigma 0.5 over 3 x 3, 64 ms per frame against 7 ms for raw intensity; the low-light
  result is a 400 m mine run without ground truth, where FOVIS, ORB-SLAM and Viso2 "fail too often"; no numeric
  low-light accuracy [documented, arXiv text read through a summary]. [reading] Its case is illumination and
  low texture, not sensor noise at high gain; no evidence for our problem.
- Our cost is already invariant to gain and offset per patch, and at night there are no exposure steps
  [measured, `exposure.md` 2.5]: nothing to gain from exposure or gain compensation at night.
- Dropping the worst pixels of a patch (`NTZDROP=2`): -19 % correlation losses, accuracy unchanged on 300 s
  [measured, table 2.2].

### 3.3 Denoising and enhancement before tracking

- Our measurement: section 2.2 (median: more tracks, -9 points).
- Published: a learned denoiser (FFDNet) in front of ORB-SLAM2 gives "higher accuracy under certain conditions"
  (Sensors 2020; search summary only). "Twilight SLAM" (arXiv 2304.11310): learned enhancers (EnlightenGAN, Bread,
  Zero-DCE, Dual) help ORB-SLAM3 on KITTI / ETH3D dark sequences, help SuperPoint-SLAM only on some, and cause
  feature-detection failures on some dark ETH3D runs [documented, search summary]. I found no study of denoising
  in front of a photometric tracker with sub-pixel accuracy as the measure [not determined].

### 3.4 Keyframes under short track life

[measured] 96 % of night frames are keyframes (49 % by day). With one keyframe in the window (`NKF=1`) the host
changes at almost every frame. I found no publication on keyframe policy for this regime [not determined]. The
median run had a third fewer keyframes in 300 s (1411 against 2227 in the log's count) and was not better: no
evidence that the keyframe rate itself hurts.

### 3.5 Published night evaluations

- LaMAria (Krishnan et al., ICCV 2025, arXiv 2509.26639), challenge "low-light", 9 recordings: the published
  causal systems (DPVO, DPV-SLAM, Kimera VIO, ORB-SLAM3, OpenVINS, OKVIS2) all score low there [documented, table 3
  read through a summary]. The paper names no cause.
- "SLAM in low-light environments: project report" (Basystyi et al., arXiv 2607.17699) on sequence_4_10, 4_11 and
  three daylight ones: ORB-SLAM3, DSO and OpenVINS fail or diverge on most low-light sequences, Kimera-VIO is the
  only one to finish all five, DPVO / DPV-SLAM drift by ~100 m; no low-light technique was tested [documented,
  summary page].
- 4Seasons (Wenzel et al., arXiv 2301.01147): with inertial data ORB-SLAM3 does better at night than Basalt, which
  the authors link to feature matching against optical flow [documented, search summary only].
- Oxford Day-and-Night (Wang et al., NeurIPS 2025, arXiv 2506.04224), Aria glasses, night queries against a day
  map, share within (0.25 m, 2 deg) over five sites: SIFT 0.4-41.5 %, SuperPoint + LightGlue 10-70 %, LoFTR 10-67 %,
  RoMa 15-72 %, MASt3R 12-66 % (day queries: 70-97 % for all) [documented, tables read through a summary]. That is
  day against night on the RGB camera; our case is night against night seconds apart, on the SLAM cameras.

## 4. Question 2: motion blur

- **Weights by blur.** PROBE (Peretroukhin, Clement, Giamou, Kelly, IROS 2015, arXiv 1708.00174): tracking errors
  stay "approximately zero-mean" while "their variance increases with blur" (checkerboard data, no numbers), and a
  learned scalar scales each feature's covariance; predictors are an image blur metric, the angular rate and
  acceleration magnitudes, local entropy, flow variance and frequency content; gains on KITTI are mixed (lower
  error than the plain baseline on 6 of 10 sequences) [documented, ar5iv text read through a summary]. Wu, Chen, Sreenath, Mueller
  (arXiv 2204.03134, perception-aware planning): a feature is a streak of length exposure x image speed, taken as
  uniformly distributed along it, variance (exposure x speed)^2 / 12 along the motion plus an isotropic sigma_n^2
  [documented, equations 13-14 read in the text]; it is used as a planning cost and not compared with tracking
  errors. Cong et al. (Sensors 2025): covariance from a Laplacian blur score in VINS, "significant improvements"
  on EuRoC / TUM-VI [documented, abstract only]. **This is the user's directional idea as published; nobody I found
  validates the b^2 / 12 size.** Ours: the fitted coefficient is 0.059 along and 0.015 across for the survivors
  (physical: 1) [measured, `nt_status.txt`]; on the RGB camera the residuals are flat to ~4 px and then grow like
  1 + (b / 5-6 px)^2 [measured, `rg2_status.txt`]. [reading] A uniform exposure smears a patch symmetrically
  about the mid-exposure position, and an alignment finds that centre; the error comes from the lost gradient
  along the motion and from the mismatch with a differently smeared template, not from b / sqrt(12). The measured
  form (flat, then quadratic with a scale of the patch width) is the right family; its use has not shown a gain
  (section 2.2).
- **Blur-aware photometric models.** Jin, Favaro, Cipolla, "Visual tracking in the presence of motion blur"
  (CVPR 2005): match by blurring the template instead of deblurring the image [documented, through the follow-up].
  Mei and Reid, "Modeling and generating complex motion blur for real-time tracking" (CVPR 2008). Park, Lepetit,
  Woo, "ESM-Blur" (ISMAR 2009; TVCG 2012): the second-order template tracker with the blur in the model,
  converges under heavy blur [documented, abstracts]. Lee, Kwon, Lee, "Simultaneous localization, mapping and
  deblurring" (ICCV 2011): blur-robust data association plus deblurring [documented, abstract]. MBA-VO (Liu, Zuo,
  Larsson, Pollefeys, ICCV 2021): direct odometry on DSO; per frame the pose at the start and at the end of the
  exposure, the sharp keyframe patch re-blurred by averaging its warps at poses interpolated across the exposure;
  keyframes made sharp by a deblurring network (140 ms per image), tracking 34 ms per frame, both on a laptop
  RTX 2080 [documented, the text in `llr_dl/mbavo`]. It has no inertial sensor and needs sharp keyframes.
- **How it fits us** [reading]. Our kernel is known without estimation: image velocity at the patch from the
  gyroscope (and the velocity for near points) times the exposure, which is what `NTBLUR` already computes. Both
  the template (made in the host frame, smear k_h) and the target (smear k_t) are blurred, so neither is "sharp".
  Convolution commutes: template * k_t and target * k_h carry the same total smear. So the alignment can compare
  the template smeared with the target's kernel against the target smeared with the host's kernel, with no
  deconvolution and less noise. For a 5 x 5 patch and kernels up to ~8 px that is 3-5 bilinear samples per pixel
  along a line: about 0.5 M samples per frame for 500 points and a few iterations, 1-2 ms with the AVX2 sampler.
  It needs a margin of pixels around the stored template (or the host image). (The cross-relation between two
  differently blurred images of one scene is the basis of multichannel blind deconvolution; from memory, no
  source re-read.) Ceiling: 22 % of the correlation losses. It also leaves alone the case of equal smear in both
  frames, which is the common one in a steady turn.
- **Deblurring with inertial kernels.** Joshi et al., "Image deblurring using inertial measurement sensors"
  (SIGGRAPH 2010; from memory). Mustaniemi et al., "Fast motion deblurring for feature detection and matching
  using inertial measurements" (ICPR 2018, arXiv 1805.08542): gyroscope kernels, real time, more key points, higher
  repeatability and better localization with classical detectors [documented, abstract]. [reading] For detection in
  a matcher thread this could matter; for the photometric tracker the cross-blur is cheaper and does not amplify
  noise.
- **Selecting frames.** Luan et al., "Towards robust visual odometry by motion blur recovery" (Frontiers in Signal
  Processing 2024): blur length per frame from the inertial rotation, frames classed sharp / removable /
  repairable, repairable ones through a deblurring network (~1 s per image); on their own data the trajectory error
  falls from 2.3-3.0 to 0.1-0.2 against ORB-SLAM3 [documented, summary]. [reading] The transferable part is the
  cheap one: use the predicted blur to decide where references are made (item 5). Dropping whole frames does not
  fit a filter that needs every inertial interval closed by a frame.
- **Which fits a sliding-window filter at our rate**: blur-dependent weights (a few operations per observation,
  exists), reference selection by blur (free), cross-blur alignment (1-2 ms). Not: estimating the intra-exposure
  motion visually (MBA-VO; we have the gyroscope), deblurring networks per keyframe (96 % of night frames are
  keyframes).

## 5. Question 3: learned methods

| method | what | cost (as published or measured) | note |
|---|---|---|---|
| SuperPoint + LightGlue (ICCV 2023) | sparse, detector + transformer matcher | matcher 150 pairs/s at 1024 points on an RTX 3080 (compiled, adaptive), 20 pairs/s at 512 points on an i7-10700K CPU [documented, repository README] | extraction on a laptop CPU ~3 images/s at VGA [documented, secondary summary of the XFeat table] |
| XFeat (CVPR 2024) | light detector / descriptor | ~27 images/s at VGA on an i5-1135G7 CPU, "up to 5 x faster" than other learned features [documented, paper claim through summaries] | the CPU candidate among learned extractors |
| AirSLAM (arXiv 2408.03520), AirVO (IROS 2023) | learned points and lines + LightGlue every frame | 73 Hz on a PC, 40 Hz embedded [documented, abstract] | "illumination-robust"; I did not read its low-light tables |
| Light-SLAM (arXiv 2407.02382) | SuperPoint + LightGlue in an ORB-SLAM2-like system | 95 ms per frame (337 ms before optimization), i5-12400F + RTX 3060 [documented, text] | on 4Seasons night sequences lower error than ORB-SLAM2, which fails on some |
| Hamesse et al., "Practical deep feature-based VIO" (ICPRAM 2024) | SuperPoint + LightGlue as the tracker of VINS-Mono, every frame | i9-11900H + RTX 3080 [documented, text] | every-frame use; the paper's subject is limiting the number of matches |
| LoFTR (CVPR 2021), RoMa (CVPR 2024), MASt3R (ECCV 2024) | dense or semi-dense, pair-specific | heavy; no timing read today [not determined] | no persistent key points: a track over several frames needs the correspondences sampled at fixed anchor pixels |
| LoMa (Nordstrom et al., ECCV 2026, arXiv 2604.04931) | DaD detector, DeDoDe descriptor, LightGlue-derived matcher; public, ONNX | section 6.1 | separate extraction (cacheable) and matching |

- **Robustness at night**: section 3.5 (Oxford Day-and-Night) and the LoMa paper's table on that data, night
  queries, (0.25 m, 2 deg): LoMa-B 54.7 %, LoMa-G 58.9 %, SuperPoint + LightGlue 43.4 %, ALIKED + LightGlue 42.8 %
  [documented, paper read through a summary]. LoMa's training data: no night pairs described; its benchmark
  HardMatch includes "night-day transitions" [documented].
- **Pixel precision.** Learned key points are less precisely located than SIFT's: the SuperPoint paper itself
  reports SIFT with the lowest localization error and better sub-pixel homographies; several structure-from-motion
  comparisons give SIFT ~0.1-0.8 px against SuperPoint ~0.15-1.3 px reprojection error [documented, search
  summaries of four sources of unequal quality]. LoMa reports thresholds of 3-10 px and pose AUC, nothing below
  3 px [documented]. On our cameras the loop-closure session's median PnP errors with LoMa-B are 0.87 and 1.66 px
  on two returns (stereo triangulation included) [measured by that session]. Our photometric observations: 0.19-0.24
  px [measured]. [reading] A learned match is 4-6 times coarser than a photometric alignment; it must enter with its
  own sigma (~1-1.5 px), or serve as the starting point of a photometric refinement where the patch passes.
- **Learned enhancement**: section 3.3.

## 6. Question 4: the sporadic matcher thread

### 6.1 LoMa as the loop-closure session runs it [their files, read only: `loop_closure/LOMA.md`, `README.md`, `experiment/README.md`, `experiment/INT8.md`, `out/sequence_1_20*/RESULTS.md`]

- What: commercial-data LoMa-B weights exported to three ONNX graphs; Rust runner on ONNX Runtime 1.22, CUDA, mixed
  FP16, RTX 2080 Ti (11 GB). Detector on the native 640 x 480 SLAM image with sub-pixel refinement, 2048 points;
  descriptor (DINOv2-based, 256-d) on a 784 x 784 copy with the grey plane in three channels; matcher on two cached
  feature sets. Extraction once per image, cached; matching any two caches later.
- Output: per pair a CSV of indices, **pixel coordinates in the original image with the first pixel centre at
  (0, 0)**, and a confidence. (Upstream COLMAP uses the pixel-corner convention, HLoc subtracts 0.5; the session
  notes a half-pixel error would bias every residual. Which convention `srif`'s camera model uses I did not check
  [not determined].)
- Time and memory [measured by that session on 2026-11-26, passed on by the coordinator; this replaces the 2.34 s
  per image of the first version of this report, which was the obsolete plain-CUDA path]: LoMa-B, TensorRT 10.9
  FP16 through ONNX Runtime 1.22, RTX 2080 Ti, batch 1, warm, median of 50 calls, GPU copies included, decoding
  excluded. SLAM image 640 x 480: detector 13.0 ms, descriptor 89.6 ms, CPU resize to 784 x 784 14 ms: **~105 ms
  per image**; matcher **13.4 ms per pair** on TensorRT, 52 ms on the plain CUDA path (the CLI's default); both
  images and one match ~225 ms. GPU memory 2.2-2.4 GB for the extraction, 0.7 GB for the CUDA matcher. First call:
  engine build ~4 min without the cache, session creation ~10 s with it; every CLI call reloads the models, so a
  thread needs a resident process. The old INT8 bundle for the SLAM cameras must not be used (wrong DINOv2 output
  in TensorRT 10.9). My own run of the CLI (Focused check): 0.156 s per image and 62 ms per pair wall time, model
  loading, PNG decoding and file I/O included [measured].
- Evaluation: sequence_1_20 (day) only. Stereo: 116 s return, 815 matches, 588 two-view inliers, 37 stereo-PnP
  inliers, pose against the pseudo-reference 0.16 m and 2.43 deg; a 91 s return 0.96 m and 6.64 deg. RGB two-view
  rotations against our filter: median 2.4 deg, 90th percentile 24 deg; one pair with 198 inliers on repeated
  paving stones is wrong by 108 deg. **No night recording, no trajectory-accuracy result.**

### 6.2 What the filter offers today [reading of `srif/core/README.md`, `BRACKET.md`, `report/reacquisition.md`; measured where marked]

- Window: the newest 5 frames (0.5 s at 10 Hz) and 1 keyframe as states, 30 latent directions, then the dense prior.
  A frame's pose is gone 0.5 s after its image unless something keeps it.
- Historical keyrigs (`HIST=1`, in the default K): the 6 pose scalars of a former keyframe stay dense variables
  (up to 8 rigs, one per 45 deg yaw cell within 2 m, dropped after 120 s or 10 m); points are held in the rig's
  body with rows on the point and the calibration; a later observation is a raw factor on (observing frame,
  point, rig pose). Cost: 6 dense columns per rig, +22 % time with ~6.5 rigs [measured, `reacquisition.md`].
- Points are anchored only from the keyframe's own stored observations (`Fr::kobs`), and found again by aligning
  the stored 5 x 5 template within 12 px of the prediction (`HISTMAXD`), with a consensus test.
- An observation input with kinds exists (`io.rs`: "frame id cam px py kind", kind 2 = "landmarks seen again",
  weight `WMAP`), and tracks may have gaps of up to `GAPMAX` frames (300 in `run.sh`).

### 6.3 How the result should enter

| way | verdict |
|---|---|
| **Point observations hosted in a retained rig** | **Yes.** A matched key point of an older retained rig A becomes a point anchored in A (bearing from its pixel; inverse distance from A's stereo match, or the keyrig rule for one camera, `HISTRHOSD`); every later match is an ordinary observation factor. Nothing is summarized, the calibration columns take part, the gate and Huber apply per observation. It is the keyrig path with another source of points and of re-observations. |
| Relative rotation / pose factor between two retained states | **No.** The matcher's two-view and PnP poses are off by 2-7 deg and 0.2-1 m against the reference on sequence_1_20 [measured by the loop-closure session]; our filter's prediction across 2-120 s is far better than that, so such a factor either does nothing (honest covariance) or harm. It also throws away the per-point information and would count it twice if the points were used as well. The filter's prediction is useful the other way round: as the gate for the matches (6.5). |
| Delayed update on a state still in the window | **Not possible as such**: the window is 0.5 s, the matcher needs 0.3-0.7 s after the image, and the pairs span seconds. It becomes the first way once the query rig is retained. |

[reading] Retaining the query rig is the square-root-filter form of stochastic cloning (Roumeliotis and Burdick,
ICRA 2002; from memory): the pose stays a variable until the delayed measurement has arrived, then it is
eliminated exactly. Published relatives: VINS-Mono's relocalization (old keyframe pose held fixed, its features
added to the window; Qin et al. 2018; from memory); the Schmidt-MSCKF with keyframes as nuisance states and one
keyframe matched per image (Geneva, Eckenhoff, Huang, ICRA 2019) and its SLAM form with "keyframe-aided 2D-to-2D
matching" (Geneva, Maley, Huang, CVPR 2019) [documented, abstracts]. Ours keeps the retained poses as full
variables, which is stronger than both. I found no published system that runs a learned matcher every few seconds
in a side thread and feeds delayed point observations to a filter [not found in one search; not a claim that none
exists].

### 6.4 Which frames to pair

- **Query rigs.** One every ~2.5 s, or earlier when the heading has changed by more than ~30 deg or the position
  by ~1.5 m since the last one. Within the admissible half second take the frame with the smallest predicted blur
  (gyroscope x exposure, known before the image): at night the median is 1.7 px and 14 % of the frames exceed
  4 px, so the choice matters [reading; how often a frame below 1 px is available within 0.5 s: not measured].
  Both SLAM images are extracted (2 x 2048 points with LoMa; 900 with SIFT in SLAM Dunk's setting).
- **Pairs per query** (each is one matcher call on cached features):
  1. left-right at the query time: depth for the anchors. The cameras share ~28 % of the view; at night the
     photometric stereo search gives a depth to only 4 % of new points [measured], so this is where a descriptor
     matcher may add metric information the front end lacks.
  2. the query against the previous 2-3 query rigs (2.5, 5, 7.5 s), same camera, and the cross-camera
     combinations when the predicted views overlap (the loop-closure session's field-of-view test from the
     filter's poses). This chains tracks over 5-10 s, the range SLAM Dunk's night SIFT tracks cover (median
     3.2 s, a third above 5 s) [measured].
  3. the query against standing keyrigs of other yaw cells whose predicted view overlaps: the return after a turn,
     which is what the keyrigs were made for. Today this relies on the 5 x 5 template passing the correlation
     test after seconds, at night with 1/3 of the daytime yield [measured, section 2.1].
  Budget: 6-10 pairs per query.
- A retained query rig can simply be the keyrig mechanism's adoption with one more reason (adopt for T seconds
  whatever it hosts), promoted to a normal keyrig if its cell is empty, eliminated otherwise once its matches are
  in. Extra dense columns: 6 per pending rig, 1-3 pending at a time if the last 2-3 query rigs are kept as match
  partners (18 columns; the keyrigs cost 6 each and +22 % time at ~6.5 rigs).

### 6.5 Outliers

1. Matcher confidence, mutual assignment (given).
2. **The filter's own prediction as the geometric gate**: the relative pose of the two retained rigs is known to
   centimetres and hundredths of a degree over seconds, so the epipolar distance of a correct match is a few
   pixels at most; test it with the pose covariance instead of running RANSAC from nothing. This removes the
   failure seen by the loop-closure session (a self-consistent wrong pose on repeated paving stones). Repetition
   along the epipolar line remains.
3. For anchors with stereo depth: the predicted pixel, not only the line (the `HISTMAXD` idea with a wider radius).
4. Consensus per pair as for the keyrigs (`HISTNMIN`, `HISTCONS`), then Huber and the chi-square gate in the
   filter. No gate exemption for these observations.
5. A sigma of their own: 1-1.5 px for LoMa, ~0.5-1 px for SIFT with its scale (SLAM Dunk weights by scale)
   [reading of section 5]. Optional refinement: start a photometric alignment of the anchor's patch at the matched
   place; where it passes, use its position and weight (0.2-0.3 px). Unverified; the patch has changed over
   seconds.
6. A match is withdrawn with its point: these points are ordinary points with raw rows until linearized, so the
   first observations can be held raw for one more query before they are committed.

### 6.6 Latency, threads, cost

| | LoMa-B, TensorRT FP16, resident process | RootSIFT (SLAM Dunk's setting) |
|---|---|---|
| extraction per query rig (2 images) | 0.21 s [measured by the loop-closure session: 105 ms per SLAM image] | ~0.1-0.2 s on the CPU [from SLAM Dunk's log: 2820 images and 21 328 pairs in 308 s, threads unknown] |
| matching, 6-10 pairs | 0.08-0.13 s with the TensorRT matcher (13.4 ms per pair), 0.3-0.5 s on the CUDA path (52 ms) | included above |
| result after the image | 0.3-0.7 s (3-7 frames at 10 Hz) | 0.2-0.4 s |
| memory | 2.2-2.4 GB GPU (+0.7 GB for the CUDA matcher) | none |

- Filter thread: receives a few hundred observations every 2.5 s (it handles ~800 per frame) and keeps 6-18 more
  dense columns. [reading] Negligible next to the 57.7 ms per frame, except for the columns: about +4 % of time per
  retained rig, from the keyrig measurement (+22 % for ~6 rigs).
- Determinism: results must not depend on thread timing. Deliver the matches at a fixed frame offset after the
  query (for example 10 frames), not when the thread happens to finish.
- New code: the retained query rig (small, in `hist.rs`), an entry for observations addressed to a retained rig and
  not to the newest frame, anchoring a point from a pixel (and its stereo partner), the thread and its queue, the
  gate of 6.5. With FEJ the delayed factors are linearized at the estimates of that moment for poses that already
  have prior rows; the keyrigs do the same and are measured to work, but more and later factors make this the
  place to look if the heading becomes inconsistent [reading].

### 6.7 Accuracy at night, and the cheap way to find out

- LoMa on our night images: measured after this section was written, see the Focused check at the top (viable;
  measurement 1 below is done). The first version read: **never measured**. Proxies: night-night descriptor matching works with plain SIFT on
  these recordings at about 36 % of the daytime yield (88-111 observations per image against 244-305) [measured
  here]; learned matchers hold up better than SIFT in
  the dark in day-night localization (section 3.5) [documented]. Neither is the number needed.
- Two measurements settle most of it without touching the estimator's code:
  1. **Yield**: the loop-closure session's `extract` / `match-batch` on sequence_4_11, query rigs every 2.5 s,
     pairs at 2.5 / 5 / 7.5 s and left-right; count matches that pass the filter-prediction gate (using the K
     trajectory), against SIFT's on the same pairs.
  2. **Ceiling (item 1)**: SLAM Dunk's `tracks_ba.bin` (t_ns, camera, track id, pixel) for 4_10, 4_11 and the dark
     test recordings converted to observation lines of kind 2 on the filter's frames, tracks cut where two
     consecutive observations are more than ~20 s apart (the revisit merges; loop closure is another subject),
     `WMAP` for ~1 px, `HIST=1`. Zero latency, so an upper bound on what a thread could give. To check first: that
     SLAM Dunk's key frames fall on the filter's 10 Hz frames (both take every second image; parity not checked),
     that the online front end and an external observation file can be used together (I read the format, not the
     code path), and the pixel convention.

### 6.8 Against simply relaxing the correlation test

| | relaxing the test (noise-aware) | sporadic matcher |
|---|---|---|
| what it adds | more observations of the kind we have: tracks of 0.3 s made somewhat longer | observations across 2.5-10 s and across turns; stereo depth at night |
| evidence on our data | "rescues 46 % of the lost matches" is a count [measured]; as accuracy: -4 points (0.65 at high gain), divergence (`NTZN=0.2`, 300 s, 1 sample), -9 points with the median filter that removes 83 % of the losses | re-observation after seconds took the night from 55 to 83 (keyrigs); the batch with SIFT tracks has 90.6 / 93.6; nothing measured for the thread itself |
| precision per observation | 0.2-0.4 px where the patch has contrast; unknown and anisotropic for the rescued ones | LoMa ~0.8 px per key point at night, 0.5-0.6 px by day [measured, Focused check]; SIFT not measured |
| cost | a few lines; needs the weights of item 3 to be safe | new code in the filter and a thread; GPU for LoMa |
| risk | shown above | false matches on repeated structure; consistency of delayed factors |

[reading] They are not alternatives. Counting information only (sigma / focal length / sqrt(points) per link,
focal length 241.6 px): a chain of eight 0.3 s photometric links (0.3 px, ~200 points) gives a heading increment
over 2.5 s with ~0.25 mrad of random error, one 2.5 s matcher link (1.5 px, ~100 points) ~0.6 mrad. On noise the
thread loses. Its case is the one the keyrigs made: a re-observation after seconds ties down what the chain lets
drift systematically, and 2.5 m of baseline gives depths the 0.3 s tracks never reach. If the oracle test of
item 1 shows no gain, this reading is wrong and the thread is not worth building for accuracy.

## 7. Question 5: how each item would be tested

Common protocol [reading of section 2.2]: the default's own two samples differ by 3 and 8 points on the training
recordings, so a decision needs both recordings x two samples (four official scores) per variant and the five dark
test recordings (4_3, 4_5, 4_2 with `RESTPH=1`, 4_6, 4_7; path error against the SLAM Dunk batch, `out/jobs/s4_path.py`,
blind below ~1 m on 4_2, 4_3, 4_5). Take a change as a gain when the mean of the four scores rises by more than ~3
and the path error is not worse on at least four of the five. Daylight guard: switches that act from gain 8 leave
daylight untouched; anything else also on sequence_2_11 and 1_20.

| item | expected gain at night | cost | risk | test |
|---|---|---|---|---|
| 1 SIFT oracle | decides item 2 | script + ~12 runs | low | 6.7 (2): K against K + SIFT tracks at lags <= 5 / 10 / 20 s |
| 2 matcher thread | 0 to +8 (ceiling: batch) | high (filter + thread) | medium | first the yield count 6.7 (1); then SIFT thread against the oracle; then LoMa against SIFT |
| 3 information weights + noise test | -2 to +3 | low-medium | medium | first weights alone at the present threshold (should be neutral); then the noise test; 300 s screens on 4_11 before full length, since `NTZN` diverged in 20 s |
| 4 blur: weights / cross-blur | 0 to +3 | low / medium | low | weights: four runs per variant are missing for NTBZ and NTDp; cross-blur: correlation losses by blur class (`NTZLOG`) before any score |
| 5 references by blur | small | low | low | point creation and anchoring refused above 2 px when a sharper frame is near; life and score |
| 6 level-1 alignment at high gain | unknown | low | medium | with item 3 only; compare with the median runs |

## 8. What I could not determine

- **LoMa on our night images**: yield and precision are now measured (Focused check). Still open: false matches
  along the epipolar line (the test is nearly one-dimensional), the darker test recordings, and above all whether
  these correspondences improve the trajectory.
- (Resolved after the first version: the extraction time of LoMa for the SLAM cameras with TensorRT is ~105 ms per
  image, section 6.1; the yield and precision of LoMa at night are in the Focused check.)
- **Why the median filter loses 9 points and why `NTZN=0.2` diverges**: logs read, causes not analysed. The 4_10
  median trajectories are on disk unscored (scoring them is one command, `out/jobs/nt_score.sh`; I did not run it).
- **Whether the noise-aware admission helps once the weights are right**: no run exists.
- **Blur weights**: no variant has four runs on the two recordings except isotropic and directional fitted; the
  two best single runs (physical directional, blur-relaxed threshold) are one sample per recording.
- **The share of ZNCC losses a cross-blur model would recover**: only the ceiling (22 %) is derived.
- **Park et al. 2017 (census under noise), PROBE's numbers on blur, Robinson and Milanfar's formula, AirSLAM's
  low-light tables, Twilight SLAM's tables, the 4Seasons night table, Cong et al. 2025**: I had abstracts or search
  summaries, not the full texts. Items marked "from memory" (DSO, Basalt, ROVIO, ORB-SLAM3, VINS-Mono
  relocalization, stochastic cloning, template update, Joshi et al., the cross-relation) were not re-read today.
- **Timing of LoFTR / RoMa / MASt3R at 640 x 480**, and CPU timing of SuperPoint and XFeat from primary tables:
  not read.
- **DM-VIO at night**: no evaluation found.
- **A published system with a sporadic learned-matcher thread feeding a filter**: none found in one search.
- **Pixel convention of `srif` against LoMa's output; whether SLAM Dunk's key frames coincide with the filter's
  frames; whether the online front end accepts an external observation file at the same time**: to check before
  item 1.
- **How often a low-blur frame is available within 0.5 s at night**: not measured (the per-frame blur is in
  `out/s4_light/<seq>_frames.csv`).
- **Why the brief says 20 Hz and ~50 ms**: the logs say 10 Hz and 57.7 ms; if a 20 Hz configuration exists I did
  not find its runs.

## 9. Sources

Low light, costs, noise
- Engel, Koltun, Cremers. Direct Sparse Odometry. TPAMI 2018. https://arxiv.org/abs/1607.02565
- von Stumberg, Cremers. DM-VIO: Delayed Marginalization Visual-Inertial Odometry. RA-L 2022. https://arxiv.org/abs/2201.04114
- Usenko, Demmel, Schubert, Stueckler, Cremers. Visual-Inertial Mapping with Non-Linear Factor Recovery. RA-L 2020. https://arxiv.org/abs/1904.06504
- Bloesch, Omari, Hutter, Siegwart. Robust Visual Inertial Odometry Using a Direct EKF-Based Approach. IROS 2015.
- Campos et al. ORB-SLAM3. T-RO 2021. https://arxiv.org/abs/2007.11898
- OpenVINS configuration: https://github.com/rpng/open_vins (config/euroc_mav/estimator_config.yaml)
- VINS-Mono configuration: https://github.com/HKUST-Aerial-Robotics/VINS-Mono (config/euroc/euroc_config.yaml)
- Robinson, Milanfar. Fundamental Performance Limits in Image Registration. IEEE TIP 2004. https://users.soe.ucsc.edu/~milanfar/publications/journal/MotionPerformanceFinal.pdf
- Park, Schoeps, Pollefeys. Illumination Change Robustness in Direct Visual SLAM. ICRA 2017. https://dblp.org/rec/conf/icra/ParkSP17
- Alismail, Kaess, Browning, Lucey. Direct Visual Odometry in Low Light Using Binary Descriptors. RA-L 2017. https://arxiv.org/abs/1604.00990
- Twilight SLAM: Navigating Low-Light Environments. https://arxiv.org/abs/2304.11310
- Savinykh et al. DarkSLAM: GAN-assisted Visual SLAM. https://arxiv.org/abs/2206.02199
- Krishnan et al. Benchmarking Egocentric Visual-Inertial SLAM at City Scale. ICCV 2025. https://arxiv.org/abs/2509.26639
- Basystyi et al. SLAM in Low-Light Environments: Project Report. https://huggingface.co/papers/2607.17699
- Wenzel et al. 4Seasons: Benchmarking Visual SLAM and Long-Term Localization. https://arxiv.org/abs/2301.01147
- Wang et al. Seeing in the Dark: the Oxford Day-and-Night Dataset. NeurIPS 2025. https://arxiv.org/abs/2506.04224
- Song et al. Matching in the Dark. ICCV 2021. https://arxiv.org/abs/2109.03585 (found, not used: RAW images)

Motion blur
- Liu, Zuo, Larsson, Pollefeys. MBA-VO: Motion Blur Aware Visual Odometry. ICCV 2021. https://arxiv.org/abs/2103.13684
- Peretroukhin, Clement, Giamou, Kelly. PROBE: Predictive Robust Estimation for Visual-Inertial Navigation. IROS 2015. https://arxiv.org/abs/1708.00174
- Wu, Chen, Sreenath, Mueller. Perception-aware receding horizon trajectory planning for multicopters with visual-inertial odometry. https://arxiv.org/abs/2204.03134
- Cong et al. Adaptive Covariance Matrix for UAV-Based Visual-Inertial Navigation Systems Using Gaussian Formulas. Sensors 25(15):4745, 2025. https://www.mdpi.com/1424-8220/25/15/4745
- Luan, Yang, Qin, Chen, Sui. Towards robust visual odometry by motion blur recovery. Frontiers in Signal Processing 2024. https://www.frontiersin.org/journals/signal-processing/articles/10.3389/frsip.2024.1417363/full
- Mustaniemi, Kannala, Sarkka, Matas, Heikkila. Fast Motion Deblurring for Feature Detection and Matching Using Inertial Measurements. ICPR 2018. https://arxiv.org/abs/1805.08542
- Jin, Favaro, Cipolla. Visual Tracking in the Presence of Motion Blur. CVPR 2005.
- Mei, Reid. Modeling and Generating Complex Motion Blur for Real-time Tracking. CVPR 2008.
- Park, Lepetit, Woo. ESM-Blur. ISMAR 2009; Handling Motion-Blur in 3D Tracking and Rendering for Augmented Reality. TVCG 2012. https://infoscience.epfl.ch/record/180512
- Lee, Kwon, Lee. Simultaneous Localization, Mapping and Deblurring. ICCV 2011.

Learned features and matchers, filters with keyframes
- Nordstrom et al. LoMa: Local Feature Matching Revisited. ECCV 2026. https://arxiv.org/abs/2604.04931 ; https://github.com/davnords/LoMa
- Lindenberger, Sarlin, Pollefeys. LightGlue. ICCV 2023. https://arxiv.org/abs/2306.13643 ; https://github.com/cvg/LightGlue
- Potje et al. XFeat: Accelerated Features for Lightweight Image Matching. CVPR 2024. https://arxiv.org/abs/2404.19174
- Xu et al. AirSLAM. https://arxiv.org/abs/2408.03520 ; AirVO. https://arxiv.org/abs/2212.07595
- Zhao et al. Light-SLAM. https://arxiv.org/abs/2407.02382
- Hamesse, Vlaminck, Luong, Haelterman. Practical Deep Feature-Based Visual-Inertial Odometry. ICPRAM 2024. https://www.scitepress.org/Papers/2024/123202/123202.pdf
- Geneva, Eckenhoff, Huang. A Linear-Complexity EKF for Visual-Inertial Navigation with Loop Closures. ICRA 2019. https://udel.edu/~pgeneva/downloads/papers/r08.pdf
- Geneva, Maley, Huang. An Efficient Schmidt-EKF for 3D Visual-Inertial SLAM. CVPR 2019. https://arxiv.org/abs/1903.08636
- Qin, Li, Shen. VINS-Mono. T-RO 2018. https://arxiv.org/abs/1708.03852

Ours
- `report/low_light.md`, `report/lowlight/nightfix_study/nt_status.txt`, `report/set4_scores.md`, `report/rgb_camera.md`,
  `out/jobs/rg2_status.txt`, `report/reacquisition.md`, `report/exposure.md`, `srif/core/README.md`,
  `srif/core_night/src/photo/night.rs`; logs and scores named in section 2.
- The loop-closure session (read only): `loop_closure/LOMA.md`, `README.md`, `experiment/README.md`,
  `experiment/INT8.md`, `out/sequence_1_20/RESULTS.md`, `out/sequence_1_20_rgb/RESULTS.md`; `LC.md`, `LC_IMPL.md`.
- SLAM Dunk's code (read only): `engine/image_features.py`, `photometric_features.py`, `high_gain_refit.py`,
  `sift_tracks.py` (as described in `LC.md`).
