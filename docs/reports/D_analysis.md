# D: what is specific to R_04 and R_06 (N9 against H1)

Data analysis only, no estimator runs. Scripts: `out/jobs/d_*.py` (run with `out/jobs/d_run.sh <script>`), tables
`out/report/d_tab*.txt`, `d_alltags.txt`, `d_jumps.txt`, `d_verg.txt`, figures `out/report/d_fig*.png`, per-frame
features `out/report/d_cache_<seq>.npz`, per-window results `out/report/d_win.pkl`.

## In brief

* **R_04: the whole N9-H1 difference is one constant.** H1 reports every 5 s displacement about 0.4 % longer than N9
  does (mean scale error +1.36 % against +0.94 %; H1 worse in 47 of 49 windows; the five largest windows hold 21 % of
  the difference). With each run's own mean scale removed, N9 and H1 both give 0.44-0.45 %, and so do 14 other
  configurations on disk. On R_04 the ranking of configurations is the ranking of their mean scale.
* **The same shift exists on five of the six recordings** (H1 minus N9: +0.28, +0.14, -0.01, +0.42, +0.26, +0.37 %
  for R_01..R_06). It hurts where N9 is already too long (R_04 +0.94, R_06 +0.42, R_02 +1.03 %) and helps where N9 is
  too short (R_05 -0.15 %). R_04 and R_06 are "special" in the sign of the bias that all causal configurations share,
  not in the response to the configuration.
* **Which setting moves the scale** (existing runs): host-relative points alone (+0.32 / +0.30 / +0.42 % on R_04 / R_05
  / R_06) or first-estimate Jacobians alone (+0.42 / +0.35 / +0.67 %); early linearization adds nothing on top; the
  elimination policy only +0.16 % on R_04. On the three easy recordings the same changes move the scale by 0.03-0.10 %.
* **The shift grows as near points disappear**: +0.73 % in windows with under 3 % of the points nearer than 2 m,
  +0.15 % with over 25 % (monotone over six bins, five recordings).
* **R_06 is three things added up**: the same shift (30-300 s: N9 0.63 %, H1 0.89 %); frame-to-frame jumps of 3-10 cm
  in every first-estimate-Jacobian configuration (H1 40 frames, N9 3, fast.cpp 0), which give H1 its cross-track
  error; and 300-345 s, where no point is nearer than 2 m and N9 runs 3-5 % short for 15 s (N8 2-3 %). The totals 0.86
  against 1.03 % hide contributions of opposite sign.
* **Repeats**: on R_04 the difference is about 100 times the run-to-run spread (N9 0.991 / 0.995 / 0.993 %, H1 1.372 % three
  times; difference 0.38 %) and does not shrink when points are dropped after 3 s (0.992 against 1.372 %). The R_06
  repeats were not finished when this was written (the first 170 s of the N9 repeat and 135 s of the H1 repeat agree
  with the originals to 0.001 % and exactly).
* Conjecture, with one piece of support: the scale difference between configurations goes with a different
  relative rotation of the two cameras (the calibration state): on R_04 and R_05 the configurations fall in the same
  two groups by final camera rotation (0.09 and 0.15 mrad apart) and by scale.

## 0. Data, definitions, caveats

* Windows as `tools/rpetime.py <pgt> 5 5`: 5 s long, every 5 s from the first frame, displacement in the body frame of
  the window start, nearest samples (ground truth at 20 Hz has a sample at every frame time). My implementation
  reproduces every `.rpe` file to the printed digits. Summaries use the windows with at least 2 m of motion that start
  at least 1 s after the first frame (22 / 26 / 25 / 49 / 57 / 74 windows for R_01..R_06), as rpetime does.
* Split of a window's error vector e (estimated minus true displacement, taken to the ground-truth world frame, whose
  z axis is gravity: the attitudes of estimate and ground truth differ by a rotation about z to 0.1 deg): **along** the
  true displacement (scale), **across** it in the horizontal plane (heading), and the **remaining** direction (vertical
  when walking level). The three are orthogonal, so their squares add up to |e|^2 and nothing remains. "Scale error" of a
  window is (estimated / true displacement length - 1); with path lengths in 0.5 s steps instead of the chord the
  recording totals are the same to 0.05 % (`d_tab4.txt` M). The rotation error is rpetime's.
* N9 does not exist on disk for R_02 and R_03; tag V2 has the same settings (and the numbers of the task's table) and is
  used under the name N9 there.
* F1 (fast.cpp) ran on the dumped tracks, which are cut at gaps of 3 s (the dump used the default `GAPMAX=30`), N9 and
  H1 at 30 s.
* Batch = `~/vio_ref/viba_ref/out_ours/<seq>/XG1/traj.txt` (offline adjustment with all calibration free, on the
  observations of another run of fast.cpp). Used as a second reference and as a "what is achievable" line.
* Scene depth is my own triangulation of every track (first and last observation, ground-truth poses, extrinsics of
  the tracks file; 88-94 % of the observations get a depth, median reprojection angle 0.11 deg). "Near" = nearer than
  2 m, "far" = beyond 10 m, among the triangulated points of a frame.
* Keyframes over time are replicated from the observation ids with brk's rule (70 % overlap, at most 10 frames); the
  count is 5-12 % below the logs because gated tracks are not removed (R_04: 744 against 798).
* One run per configuration except where repeats are named. All intervals in brackets are bootstrap 95 % intervals over
  windows of that one run, i.e. they measure how uniform a difference is along the recording, not run-to-run spread.

## 1. Is the difference larger than the run-to-run spread?

Repeats on R_04 (`d_rep.txt`, `d_fig9_repeats.png`; n1, n2, h1, h2 = the same settings with `SIGPX` changed by 1e-7
and 2e-7; ng, hg = `GAPMAX=30`, points dropped 3 s after their last observation):

| R_04 | error % | mean scale % | error, mean scale removed % | ATE m | largest distance to the original |
|---|---|---|---|---|---|
| N9 | 0.991 | +0.944 | 0.454 | 0.572 | |
| N9 repeat n1 | 0.995 | +0.948 | 0.451 | 0.572 | 19 mm |
| N9 repeat n2 | 0.993 | +0.946 | 0.451 | 0.571 | 23 mm |
| H1 | 1.372 | +1.365 | 0.438 | 0.753 | |
| H1 repeat h1 | 1.372 | +1.365 | 0.438 | 0.753 | 0.01 mm |
| H1 repeat h2 | 1.372 | +1.365 | 0.438 | 0.753 | 0.07 mm |
| N9, points dropped after 3 s (ng) | 0.992 | +0.946 | 0.457 | 0.573 | 22 mm |
| H1, points dropped after 3 s (hg) | 1.372 | +1.365 | 0.438 | 0.753 | 1.4 mm |

* H1 minus N9: +0.381 % [+0.315, +0.447] for the originals, +0.377 and +0.379 % for the two repeat pairs, worse in 47
  of 49 windows each time. Between repeats of N9 the error differs by 0.002-0.004 % and a window by 0.1-0.2 cm rms (2.7 cm
  between N9 and H1). The difference is about 100 times the spread.
* With points dropped after 3 s: +0.380 % [+0.312, +0.448]. It does not shrink. It could not: R_04 has 38 points in
  191461 that return after 3-30 s (0.01 % of the observations, section 3).
* The camera-rotation states at the end repeat as well: -2.439 / -2.429 / -2.430 mrad for N9 and its repeats,
  -2.354 mrad for H1 and both repeats (`d_verg.txt`; section 4).

R_06: the six runs had not finished 40 minutes after the R_04 ones started (three run at a time, load average 30).
What they had written by then (`d_partial.txt`, made by `out/jobs/d_partial.py`): the N9 repeat n1 over its first
173 s stays within 38 mm of N9 (the two separate from 48 s on) with 0.643 against 0.642 % over the 30 common windows; the H1 repeat
h1 over 135 s is identical to H1 (0.00 mm). n2, h2, ng, hg had not started or had no frames. To complete:
`out/jobs/d_run.sh d_main.py; out/jobs/d_run.sh d_rep.py` once the `.sum` files exist (`d_rep.txt`,
`d_fig9_repeats.png`; `d_tab1.txt` T2 and `d_tab2.txt` A also list the D31 pairs).

An earlier repeat of the same kind exists for N8 on all six recordings (tag N8r, `d_tab5.txt` O): the error per window
changes by 0.000-0.014 % and the trajectories stay within 0.005 mm (R_01, R_02), 0.4 mm (R_04), 22-29 mm (R_05,
R_03) and 195 mm (R_06; the two separate from 134 s on, the first fast head turn). R_06 is the recording where a rounding-size
change grows most, but its summary numbers did not move (0.79 % both, ATE 0.820 / 0.845 m), and the N9-H1 difference
there (0.166 % in total; +0.37 % in mean scale) is far above it. What the repeats cannot tell is how much of the R_06
total is luck of the kind that a different observation set would change: the bootstrap interval over windows of the
error difference includes zero ([-0.045, +0.337]) because of the 305-320 s windows; the interval of the scale shift
does not ([+0.20, +0.56]).

## 2. Where in time does the difference arise?

Figures: `d_fig1_error_series.png` (error per window, six configurations and the batch, R_04 / R_06 / R_05 / R_02),
`d_fig2_scale_series.png` (signed scale error per window), `d_fig3_decomposition.png` (the three parts, N9 and H1),
`d_fig4_where.png` (cumulative difference). Per-window listings in `d_tab1.txt` (T3).

**Error, mean scale, and the split** (`d_tab1.txt` T1; "scale mean" = mean over windows of estimated / true length - 1):

| | tag | error % | scale mean % | share of squared error along / across / vertical | rotation deg |
|---|---|---|---|---|---|
| R_04 | N9 | 0.99 | +0.94 | 0.94 / 0.04 / 0.02 | 0.109 |
| | N8 | 1.12 | +1.10 | 0.96 / 0.02 / 0.02 | 0.106 |
| | H1 | 1.37 | +1.36 | 0.98 / 0.01 / 0.01 | 0.107 |
| | H4 | 1.36 | +1.33 | 0.96 / 0.03 / 0.01 | 0.103 |
| | K1L30 | 1.36 | +1.34 | 0.97 / 0.02 / 0.01 | 0.106 |
| | F1 | 1.35 | +1.34 | 0.97 / 0.01 / 0.01 | 0.093 |
| | batch | 0.35 | +0.17 | 0.66 / 0.08 / 0.26 | 0.113 |
| R_06 | N9 | 0.86 | +0.42 | 0.92 / 0.06 / 0.02 | 0.157 |
| | N8 | 0.79 | +0.47 | 0.93 / 0.06 / 0.01 | 0.150 |
| | H1 | 1.03 | +0.79 | 0.80 / 0.19 / 0.01 | 0.150 |
| | H4 | 1.09 | +0.79 | 0.73 / 0.26 / 0.01 | 0.146 |
| | K1L30 | 1.09 | +0.83 | 0.77 / 0.22 / 0.01 | 0.152 |
| | F1 | 1.18 | +0.94 | 0.96 / 0.03 / 0.01 | 0.148 |
| | batch | 0.34 | +0.01 | 0.67 / 0.21 / 0.12 | 0.110 |
| R_05 | N9 | 0.77 | -0.15 | 0.90 / 0.08 / 0.02 | 0.141 |
| | H1 | 0.65 | +0.11 | 0.81 / 0.15 / 0.04 | 0.135 |
| | F1 | 0.77 | +0.06 | 0.91 / 0.07 / 0.02 | 0.130 |
| | batch | 0.34 | +0.19 | 0.76 / 0.08 / 0.17 | 0.095 |
| R_02 | N9 (V2) | 1.10 | +1.03 | 0.93 / 0.04 / 0.03 | 0.080 |
| | H1 | 1.26 | +1.17 | 0.91 / 0.05 / 0.04 | 0.077 |
| | F1 | 1.52 | +1.48 | 0.95 / 0.01 / 0.04 | 0.074 |
| | batch | 0.62 | +0.50 | 0.94 / 0.01 / 0.05 | 0.053 |

The rotation error per window is the same for every configuration and for the batch (0.05-0.16 deg): it is at the
level of the reference and carries no difference. The error is scale: 90-98 % of the squared error is along the
displacement, except H1 / H4 / K1L30 on R_06 (19-26 % across; see the jumps below). The vertical part has a mean of
-0.1 to -1.3 cm per window in the causal runs and -0.5 to -1.0 cm in the batch on every recording (`out/jobs/d_vert.py`):
it comes with the reference, not with a configuration.

**R_04: the whole recording.** H1 is worse than N9 in 47 of 49 windows; the cumulative difference rises in a straight
line (`d_fig4_where.png`, left): +50 / +26 / +39 cm in the three thirds of the recording, 114 cm in all, of which the
five largest windows hold 21 %. The scale of H1 minus the scale of N9 is +0.42 % [+0.35, +0.49]. Removing from each run
its own mean scale leaves the same error for all (`d_tab2.txt` A2, `d_fig6_recordings.png`):

| error % | N9 | N8 | H1 | H4 | F1 | batch |
|---|---|---|---|---|---|---|
| R_04 as measured | 0.99 | 1.12 | 1.37 | 1.36 | 1.35 | 0.35 |
| R_04 mean scale removed | 0.45 | 0.44 | 0.44 | 0.46 | 0.50 | 0.32 |
| R_06 as measured | 0.86 | 0.79 | 1.03 | 1.09 | 1.18 | 0.34 |
| R_06 mean scale removed | 0.69 | 0.63 | 0.75 | 0.82 | 0.72 | 0.34 |
| R_05 as measured | 0.77 | 0.69 | 0.65 | 0.69 | 0.77 | 0.34 |
| R_05 mean scale removed | 0.77 | 0.69 | 0.64 | 0.69 | 0.77 | 0.31 |
| R_02 as measured | 1.10 | 1.34 | 1.26 | 1.37 | 1.52 | 0.62 |
| R_02 mean scale removed | 0.48 | 0.54 | 0.59 | 0.62 | 0.60 | 0.48 |

Of the 25 brk tags run on R_04 (`d_alltags.txt`; two are duplicates), 18 give 0.42-0.46 % once their mean scale is
removed, with mean scales from +0.94 % (N9) to +1.45 %; the exceptions are N5 / N1 (0.63-0.65), u25a and M28c (0.56),
one keyframe without latents (s21K1, M28a: 0.64-0.71) and `DROPNK` (B1: 1.46).

By interval on R_04 (error %, mean scale in brackets; `d_tab4.txt` L):

| s | N9 | N8 | H1 | H4 | F1 | batch |
|---|---|---|---|---|---|---|
| 15-35 | 1.01 (+0.95) | 1.78 (+1.75) | 1.75 (+1.72) | 1.32 (+1.26) | 1.68 (+1.65) | 0.54 (+0.40) |
| 35-110 | 1.36 (+1.32) | 1.43 (+1.41) | 1.73 (+1.71) | 1.71 (+1.68) | 1.77 (+1.74) | 0.30 (+0.16) |
| 110-140 | 0.90 (+0.87) | 1.05 (+1.03) | 1.24 (+1.23) | 1.33 (+1.28) | 1.10 (+1.09) | 0.28 (+0.04) |
| 140-200 | 0.92 (+0.89) | 1.03 (+1.01) | 1.20 (+1.19) | 1.19 (+1.17) | 1.27 (+1.25) | 0.41 (+0.21) |
| 200-245 | 0.52 (+0.40) | 0.64 (+0.56) | 1.02 (+1.00) | 1.03 (+1.01) | 0.87 (+0.83) | 0.34 (+0.06) |
| 245-260 | 1.17 (+1.09) | 0.98 (+0.92) | 1.25 (+1.22) | 1.43 (+1.37) | 1.33 (+1.32) | 0.34 (+0.31) |

The 15-35 s of DATA.md: for the first 15 s the device stays within about half a metre (5 s displacements of
0.3-0.6 m) in a scene 2 m away, then the walk starts and within one second the median point distance goes from 2-4 m
to 13-20 m with 2-6 % of the points nearer than 2 m (`d_fig5_covariates_R_04.png`, `d_fine.py R_04_medium 0 40`). In
those seconds (17-23 s) N8 and H1 run 1.4-2.7 % long, F1 1.4-3.6 %, H4 0.7-2.2 %, N9 0-1 % (2.1 % at 22 s). This interval separates by elimination policy (N9 and H4 conservative, N8 and H1 not) and it is
the only one where N8 is as bad as H1. After 35 s N8 follows N9 and H4 follows H1. The interval is 4 of 49 windows and
holds 14 % of the N9-H1 difference: the 1-2 m loss noted in DATA.md is not what separates N9 from H1 here.

**R_06: three components** (`d_tab4.txt` J, K; `d_jumps.txt`):

| windows | N9 | N8 | H1 | H4 | K1L30 | F1 | batch |
|---|---|---|---|---|---|---|---|
| all 74 | 0.86 (+0.42) | 0.79 (+0.47) | 1.03 (+0.79) | 1.09 (+0.79) | 1.09 (+0.83) | 1.18 (+0.94) | 0.34 (+0.01) |
| 30-300 s (54) | 0.63 (+0.44) | 0.58 (+0.42) | 0.89 (+0.76) | 0.94 (+0.77) | 0.96 (+0.76) | 0.98 (+0.88) | 0.32 (-0.05) |
| 300-390 s (18) | 1.62 (+0.37) | 1.46 (+0.64) | 1.50 (+0.92) | 1.58 (+0.89) | 1.53 (+1.09) | 1.85 (+1.21) | 0.41 (+0.21) |
| without 305-320 s (70) | 0.74 (+0.58) | 0.74 (+0.58) | 1.02 (+0.82) | 1.07 (+0.84) | 1.08 (+0.87) | 1.16 (+1.07) | 0.34 (+0.01) |

1. 30-300 s: the R_04 pattern. H1 is longer than N9 by 0.32 %, the cumulative difference is a straight line, and
   H1's error is 1.4 times N9's (0.89 against 0.63 %).
2. Jumps. The estimate of the newest frame steps by more than 3 cm against ground truth between two frames (0.1 s) in 40
   frames of H1 (summing to 1.9 m), 86 of H4, 69 of K1L30, against 3 of N9, 1 of N8 and none of F1. They come in episodes
   (135 s, 250 s, 311-327 s, 339-347 s, ...). The 15 windows that contain one have a cross-track error of 6.5 cm rms in
   H1 against 2.4 cm in N9; the other 59 have 3.1 against 2.0 cm. Over all recordings and tags
   (`out/jobs/d_jumps2.py`) the jumps go with first-estimate Jacobians, not with host-relative points or early
   linearization: on R_06 `FEJ=1` gives 28 (N5), 45 (H6), 40 (H1), 71 (H3), 86 (H4) frames, `FEJ=0 RELIN=2` gives 3 (N9),
   1 (N8), 0 (H5), 5 (X1). On R_04 no configuration has any (one frame at 262 s is common to all, the last sample of the
   reference); on R_05 H4 has 16 and K1L30 6 (294-307 s), H1 none.
3. 300-345 s. For 45 s no more than 1 % of the points are nearer than 2 m (unique in the recording,
   `d_fig5_covariates_R_06.png`), 55-80 % are beyond 10 m. From 304 to 319 s every filter runs short: N9 by 2-6 % in each
   second (9 % at 318 s), N8 2-4 %, F1 1.5-2.5 %, H1 1-2.5 % with seconds of +7 to +10 % at 311, 319, 322 and 324 s that
   bring it back (`d_fine.py R_06_medium 290 330`). The three windows 305-315 s cost N9 26.6, 18.7 and 37.5 cm (H1: 9.8, 6.9, 1.8 cm). After
   345 s all filters run 1-3 % long and the batch 0.2-1.6 % long. In the last 90 s the configurations are equal
   in error (1.5-1.6 %) with scale errors of different sign.

**Controls.** R_05: all configurations share the same curve (scale errors of the windows correlate 0.84-0.95 between
configurations, `d_tab2.txt` D), -1 to -2 % at 100-150 s and +1 % at 165-180 s; H1 sits 0.26 % above N9 and is the
better one for it. R_02: +1 to +2 % for all from 50 to 95 s (the batch too: +0.7 to +1.3 %), H1 0.14 % above N9.

## 3. What is special in those recordings and intervals

**Recordings compared** (means over the 5 s windows with motion, `d_tab2.txt` C; keyframes from the logs of N9;
re-observations and track life from `d_tab3.txt` I):

| | R_01 | R_02 | R_03 | R_04 | R_05 | R_06 |
|---|---|---|---|---|---|---|
| duration s / path m | 140 / 157 | 145 / 178 | 155 / 192 | 260 / 313 | 305 / 458 | 390 / 607 |
| speed m/s | 1.20 | 1.26 | 1.34 | 1.23 | 1.52 | 1.59 |
| initial phase under 2 m per 5 s (windows) | 6 | 3 | 6 | 3 | 4 | 4 |
| standing after that | none | none | none | none | none | none |
| height change per 5 s window, mean absolute, m | 0.09 | 0.07 | 0.08 | 0.34 | 0.36 | 0.27 |
| change of travel direction within 5 s, deg | 51 | 12 | 66 | 12 | 25 | 21 |
| rotation rate (gyro), mean / 95th pct, deg/s | 32 / 56 | 22 / 42 | 42 / 80 | 41 / 82 | 57 / 109 | 58 / 110 |
| sd of accelerometer norm m/s2 | 1.35 | 1.63 | 1.47 | 1.83 | 2.11 | 2.34 |
| observations / points per frame | 860 / 671 | 756 / 580 | 751 / 610 | 747 / 595 | 726 / 595 | 721 / 580 |
| share of observations in a stereo pair | 0.44 | 0.46 | 0.37 | 0.41 | 0.36 | 0.39 |
| track age at an observation, mean s | 2.5 | 1.9 | 0.9 | 1.3 | 1.2 | 1.0 |
| track life: median s / share over 3 s | 0.4 / 9.9 % | 0.2 / 5.8 % | 0.1 / 1.6 % | 0.3 / 4.3 % | 0.3 / 3.7 % | 0.3 / 3.0 % |
| observations of points that returned after > 1 s / > 5 s | 6.1 / 5.1 % | 0.11 / 0.11 % | 1.9 / 1.5 % | 0.01 / 0.00 % | 1.3 / 1.0 % | 0.63 / 0.63 % |
| keyframes per s (N9 log) / span of 7 keyframes s | 2.8 / 2.5 | 3.0 / 2.4 | 6.3 / 1.1 | 3.0 / 2.3 | 3.9 / 1.8 | 4.0 / 1.7 |
| median point distance m | 8.9 | 10.1 | 2.8 | 11.1 | 10.2 | 11.6 |
| points nearer than 2 m / beyond 10 m | 0.11 / 0.39 | 0.09 / 0.40 | 0.29 / 0.02 | 0.14 / 0.44 | 0.13 / 0.43 | 0.09 / 0.47 |
| windows with under 5 % of the points near | 6 of 22 | 12 of 26 | 0 of 25 | 2 of 49 | 7 of 57 | 25 of 74 |
| mean scale error N9 / H1 / batch % | +0.19 / +0.48 / -0.01 | +1.03 / +1.17 / +0.50 | -0.41 / -0.42 / +0.05 | +0.94 / +1.36 / +0.17 | -0.15 / +0.11 / +0.19 | +0.42 / +0.79 / +0.01 |

What R_04 and R_06 do not differ in: observations and points per frame, stereo share, track life, keyframe rate (R_05
has all of these within their range, and H1 is better than N9 there). Re-observations after a gap are absent on R_04
(0.01 % of the observations) and 0.63 % on R_06, so the 30 s memory of points can play no large role
there (R_06: nearly all in the first 25 s). There is no standing phase after the start in any recording.

What they have:

* R_04 walks straight (12 deg of direction change per 5 s, as R_02; the others 21-66), climbs 8.5 m over the first
  135 s (slope 3-13 %) and walks back down. R_04 and R_02 are the two recordings with the largest scale bias common to all causal configurations.
  Across the six recordings the mean scale error of N9 ranks with the straightness of the path (Spearman -0.89), the
  keyframe rate (-0.83) and the stereo share (+0.77); six points, see section 5 (`d_tab5.txt` P).
* R_06 has the most windows without near points (25 of 74) and the highest rotation rates and gait accelerations; it
  is the only recording where a change of 1e-7 in a parameter changes the trajectory by decimetres (section 1).
* The intervals: R_04 15-35 s is the jump from a 2 m scene to a 13-20 m scene at the start of the walk; R_06 300-345 s
  is the stretch without any near point; R_06's jump episodes of the first-estimate configurations start at fast head
  turns (135 s: gyro mean 125, peak 283 deg/s, every track new; 278 s: 102 / 168 deg/s) or in far scenes (152-156 s,
  250 s, 311-327 s: 60-80 % of the points beyond 10 m) (`d_jumps.txt`).

## 4. Systematic signatures

**The shift H1 - N9 depends on the near points** (`d_tab5.txt` N, `d_fig8_signature.png`; windows of five recordings,
R_03 left out because 19 of its 25 windows sit alone in the last bin, where it gives +0.05):

| share of points nearer than 2 m | windows | scale N9 % | scale H1 % | H1 - N9 % (standard error) |
|---|---|---|---|---|
| under 3 % | 19 | +0.18 | +0.91 | +0.73 (0.28) |
| 3-6 % | 42 | +0.27 | +0.72 | +0.45 (0.09) |
| 6-10 % | 39 | +0.36 | +0.62 | +0.25 (0.06) |
| 10-15 % | 72 | +0.55 | +0.83 | +0.28 (0.04) |
| 15-25 % | 44 | +0.55 | +0.73 | +0.18 (0.05) |
| over 25 % | 12 | +0.58 | +0.73 | +0.15 (0.08) |

N9's own scale falls as the near points go (+0.55 to +0.18 %) and its spread over windows triples (sd 0.64 to 1.79 %);
H1's stays at +0.6 to +0.9 %. Spearman correlation of the shift with the near share over all windows, recording
means removed: -0.28 (p < 0.01); the other depth measures agree (20th percentile of the distance +0.25, mean inverse
distance -0.26); keyframe rate -0.27, new points per point -0.26; nothing else passes p < 0.01 (`d_tab2.txt` B).

**Which setting carries the shift** (mean scale %, existing runs, `d_alltags.txt`; all with `GAPMAX=300 NKIMU=1`):

| anchor of the points | Jacobians | linearized | policy | tag | R_01 | R_02 | R_03 | R_04 | R_05 | R_06 |
|---|---|---|---|---|---|---|---|---|---|---|
| frozen world | current, relinearized | when the keyframe leaves | 0 | N9 | +0.19 | +1.03 | -0.41 | +0.94 | -0.15 | +0.42 |
| frozen world | current, relinearized | when the keyframe leaves | 2 | N8 | +0.42 | +1.31 | -0.49 | +1.10 | -0.16 | +0.47 |
| frozen world | first estimate | when the keyframe leaves | 2 | N5 | - | +1.40 | -0.40 | +1.52 | +0.20 | +1.14 |
| host keyframe | current, relinearized | when the keyframe leaves | 2 | H5 | +0.51 | +1.37 | -0.43 | +1.42 | +0.14 | +0.89 |
| host keyframe | first estimate | when the keyframe leaves | 2 | H6 | +0.47 | +1.14 | -0.43 | +1.37 | +0.12 | +0.79 |
| host keyframe | first estimate | at 0.5 s | 2 | H1 | +0.48 | +1.17 | -0.42 | +1.36 | +0.11 | +0.79 |
| host keyframe | current, relinearized | at 0.5 s | 2 | X1 | +0.52 | +1.34 | -0.45 | +1.45 | +0.14 | +0.95 |
| host keyframe | first estimate | at 0.5 s | 0 | H4 | +0.40 | +1.29 | -0.39 | +1.33 | +0.09 | +0.79 |
| (fast.cpp) | | | | F1 | +0.48 | +1.48 | -0.33 | +1.34 | +0.06 | +0.94 |
| (batch) | | | | | -0.01 | +0.50 | +0.05 | +0.17 | +0.19 | +0.01 |

On R_04 / R_05 / R_06 leaving N8 by either the anchor (H5) or the Jacobians (N5) adds 0.3-0.7 %, doing both adds no
more, and the time of linearization does not matter (H6 = H1). On R_01 / R_02 / R_03 the same steps add 0.03-0.10 %;
there the larger step is the policy (N8 - N9: +0.23, +0.28, -0.08).

**Sign of the scale error against speed, slope, turning.** After the start nobody stands and the speed varies little
(sd over windows 0.07-0.15 m/s), so speed cannot be tested; within R_04 the scale error falls as the speed rises
(Spearman -0.39 for H1) but both follow time (the walker speeds up from 1.1 to 1.4 m/s while the bias falls from
+1.2 to +0.7 %). Slope (`d_tab3.txt` F, N9 / H1 mean scale %):

| | up (> +0.15 m per 5 s) | level | down |
|---|---|---|---|
| R_04 | +1.13 / +1.60 (21) | +0.96 / +1.27 (7) | +0.75 / +1.16 (21) |
| R_05 | +0.03 / +0.25 (23) | -0.28 / +0.09 (18) | -0.26 / -0.05 (16) |
| R_06 | -0.33 / +0.71 (13) | +0.65 / +0.89 (31) | +0.51 / +0.71 (30) |

Up is 0.3-0.4 % longer than down on R_04 and R_05, but on R_04 up is the first half and down the second (first / second
half: +1.18 / +0.74 for N9), and on R_06 the order is reversed for N9 by the 305-320 s windows, which climb. No slope
effect can be claimed. Turning: no correlation of the scale error with the direction change or the gyro rate within
any recording passes p < 0.01, apart from H1 on R_04 (+0.40 with the head rotation per window).

**The common bias follows the recording, not the configuration.** Scale errors of the windows correlate 0.6-0.98
between causal configurations and 0.1-0.5 with the batch (`d_tab2.txt` D).

**Camera rotation states** (`d_verg.txt`, `d_fig7_camera_rotation.png`). The logs print the final camera-rotation
states. Their combination that changes stereo depth (relative rotation about the axis perpendicular to baseline and
common viewing direction; 0.14 mrad is 1 % of depth at 10 m with the 138 mm baseline):

| final value, mrad from factory | R_01 | R_02 | R_03 | R_04 | R_05 | R_06 |
|---|---|---|---|---|---|---|
| N9 | -1.52 | -2.38 | +2.87 | -2.44 | -1.40 | -2.57 |
| N8 minus N9 | +0.02 | +0.01 | -0.01 | +0.01 | +0.06 | +0.02 |
| N5, H5, H6, H1, H4, K1L30, X1 minus N9 | -0.03..+0.04 | -0.01..+0.03 | 0.00..+0.05 | +0.08..+0.11 | +0.14..+0.15 | -0.03..+0.02 |
| their mean scale minus N9, % | +0.20..+0.33 | +0.11..+0.36 | -0.04..+0.02 | +0.39..+0.58 | +0.24..+0.35 | +0.37..+0.72 |
| the same over the last 60 s, % | +0.24..+0.47 | +0.02..+0.51 | +0.01..+0.09 | +0.47..+0.61 | +0.22..+0.40 | +0.06..+1.00 |

On R_04 and R_05 the seven shifted configurations end with the same camera rotation, 0.08-0.15 mrad from N9 and N8, in
the direction that makes stereo depth larger; applied to the median point distance that is 0.7-1.1 % of depth, the
order of the scale shift. On R_06, R_01 and R_02 the final rotations do not differ although the scales do (on R_06 the
scales of H1, H4, H6 are within 0.2 % of N9's over the last 60 s, those of N5 and X1 are not). Only the final value is
available, so this is one point per run.

## 5. Conclusions

**Measured**

1. On R_04 the N9-H1 difference is a constant difference in metric scale (+0.42 % [+0.35, +0.49]) present in 47 of
   49 windows from the first walking window to the last; nothing else differs (0.45 against 0.44 % with the mean scale
   removed; cross-track 1.4 against 1.0 cm rms; rotation equal).
2. The shift is not specific to R_04 and R_06: it is +0.14 to +0.42 % on five recordings and zero on R_03. What is
   specific is that N9's own scale error is already positive there (+0.94, +0.42 %), as on R_02 (+1.03 %), so the
   shift adds; on R_05 (-0.15 %) it cancels and H1 wins. The batch on similar observations has +0.17 / +0.01 %.
3. The shift comes with host-relative points or with first-estimate Jacobians (each alone: +0.3 to +0.7 % on R_04 /
   R_05 / R_06, under 0.1 % on R_01-R_03), not with early linearization and not with the elimination policy. The
   policy matters on R_04 at 15-35 s only (scene jump from 2 m to 13-20 m) and on the easy recordings.
4. The shift is larger the fewer points are nearer than 2 m (+0.73 % under 3 %, +0.15 % over 25 %).
5. On R_06 the difference of the totals (0.86 against 1.03 %) understates the difference over the first 300 s (0.63
   against 0.89 %) because N9 loses 3-5 % of scale in the one stretch without near points (300-345 s; N8 half as much).
   H1's larger cross-track error on R_06 comes from frame-to-frame jumps, which go with `FEJ=1` (40-86 frames against
   0-5 with `FEJ=0 RELIN=2`).
6. Neither recording has re-observations after a gap to speak of (R_04 0.01 %, R_06 0.63 % of the observations, all in
   the first 25 s). Track life, stereo share, observation counts and keyframe rate are the same as on R_05.
7. Run-to-run spread on R_04 is 0.004 % against a difference of 0.38 %, and dropping points 3 s after their last
   observation changes neither run (0.992 and 1.372 %). On R_06 the repeats were unfinished; over the first 135-173 s
   they agree with the originals to 0.001 %.

**Conjecture**

* The scale difference between configurations lives in, or is balanced by, the camera-rotation state. Support: the
  two-group split of the final camera rotation on R_04 and R_05 matches the split in scale, with the right sign and
  size. Against: no such split on R_06, R_01, R_02, and with one value per run cause and effect cannot be told apart
  (a filter that is 0.4 % long would also move its stereo rotation by about 0.06-0.1 mrad to agree with itself).
* Why host-relative points and first-estimate Jacobians act alike and act through far points: both evaluate the rows
  of a far point at a state that is not the current one (the host pose, or the first estimates), and for a point 10-20 m
  away the depth at that moment is poorly known. Not tested here; the near-share table is what points this way.
* The bias common to all causal configurations (R_02, R_04, R_06 long; R_03 short) is a stereo-calibration effect that
  the batch removes by freeing the calibration: the filter's final relative camera rotation is -2.4 to -2.6 mrad on
  the three long recordings, -1.4 to -1.5 on the two near zero, +2.9 on R_03 (rank correlation with N9's scale -0.77,
  six points). The straight-walk ranking (-0.89) is an equally good six-point story: constant velocity excites the
  accelerometer least. These two cannot be separated with six recordings.
* N9's loss at 300-345 s on R_06 is the cost of the conservative weights when no near point holds the scale (N8, the
  same with the other policy, loses half as much; in R_04's scene jump the conservative weights are the better ones).
  One interval each way.

## 6. Follow-up runs

1. **Camera rotations held fixed.** N9, N8, H5, H1 on R_04, R_05, R_06 without the rotation states (no `CAL`, or
   `CALROT=CALROT1=1e-3 CALROTRW=0`). All four then use the same (factory) rotations. If the mean-scale gap between
   N9 / N8 and H5 / H1 falls from 0.3-0.5 % to under 0.1 %, the calibration state carries the difference; if it stays,
   the rotation only follows. Printing the rotation states per frame in the normal runs (a log line) would show
   whether the two groups separate at 16-24 s on R_04.
2. **Near and far points separately.** From `XGA1.obs` make two subsets per recording with the depths already in
   `d_cache_<seq>.npz` logic (`out/jobs/d_feat.py`): tracks nearer than 5 m only, and tracks beyond 5 m only. Run N9
   and H1 on both for R_04, R_06 and R_03. Expected if far points carry the shift: no N9-H1 scale difference on the
   near subset, about +0.7 % on the far subset, and a shift appearing on R_03's far subset where there is none now.
3. **The two effects of `FEJ` apart on R_06.** X1 (H1 with `FEJ=0 RELIN=2`) already removes the jumps (5 frames
   against 40) and keeps the scale (+0.95 %). Running N9 with `HOST=1` (= H5 with `POL=0`) on R_04 / R_05 / R_06 would
   complete the table: it isolates the host anchor under N9's own policy, which no existing run does.

## Files

`d_fig1_error_series.png`, `d_fig2_scale_series.png`, `d_fig3_decomposition.png`, `d_fig4_where.png`,
`d_fig5_covariates_R_04.png`, `_R_06`, `_R_05`, `_R_02`, `d_fig6_recordings.png`, `d_fig7_camera_rotation.png`,
`d_fig8_signature.png`, `d_fig9_repeats.png`; tables `d_tab1.txt` (T1 summary, T2
paired differences, T3 window listings), `d_tab2.txt` (A scale shifts, A2 scale removed, B correlations, C recordings,
D between configurations), `d_tab3.txt` (E 1 s steps, F slope, G halves and depth, H thirds, I re-observations),
`d_tab4.txt` (J, K R_06, L R_04 intervals, M path length), `d_tab5.txt` (N near-share bins, O repeats, P ranks),
`d_alltags.txt`, `d_jumps.txt`, `d_verg.txt`, `d_rep.txt`, `d_partial.txt`.
