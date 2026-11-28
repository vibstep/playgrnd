# Low light: plan for the matcher thread, the weights and the blur (2026-11-27)

A plan only: nothing was run for it (no estimator, no LoMa, no build); it rests on `report/low_light_research.md`
(its Focused check and sections 1-8), on the code read for it, and on the logs named. Marks: **[measured]** by us,
with the file; **[documented]** by a source named; **[reading]** = my interpretation or design; **[not
determined]** = flagged. Code locations are those of `srif/core` today (file:line); `srif/core_gen`, which is to
replace it, has the same files with shifted lines (e.g. `add_frame` optimize.rs:468 -> 471, `slide` slide.rs:1139
-> 1158, `View::obs` photo/track.rs:126 -> 166); where core_gen differs I say so.

Where the code goes [reading]: a copy of **core_gen** (the project's way: `srif/core_mr`, package `srif-mr`, its own
frozen binaries under `out/jobs/mr_bin/`, a patch to merge at the end), because core_gen is the crate that stays
and it already indexes everything by camera. The 2 x 2 weights of step 3 exist only in `srif/core_night` (copy of
core): they are ported into the same copy. Every switch below is off by default, and with all of them off the binary
must reproduce its parent bit for bit (trajectory, observation log, log lines; `srif/regress.sh`), as every earlier
copy was checked.

## 0. Summary

| step | what is built | effort [reading] | the measurement that decides |
|---|---|---|---|
| 1.0 | nothing in the estimator: one script on the matches of the Focused check and the trajectories on disk | 0.5 day | do LoMa pairs disagree with the filter's own relative poses by more than their noise? (1.0) |
| 1.1-1.4 oracle | match files made offline with a causal schedule; in the filter: matcher rigs, anchoring from a pixel, delayed delivery, gates | 7-9 days, ~2 h of GPU, ~60 runs | mean official score of 4_10 / 4_11 (4 runs) against K's 83.2; path error on the 5 dark test recordings; 2 daytime recordings |
| 2 thread | a resident LoMa process and its client in the filter; live choice of the partners | 4-6 days | live run = oracle replay (same observations); latency distribution; score with drops |
| 3 weights | W1 information weights, W2 noise test, W3 admission | 4-6 days, in three gated stages | whitened residuals flat at 1; no divergence in 300 s screens; score not below K |
| 4 blur | B1 references by blur, B2 cross-blur alignment, B3 what is left for a blur term | 1 + 4-5 + 1 days | correlation losses and residuals by blur class before any score |

Order [reading]: 1.0 first (half a day, may stop steps 1-2). Steps 3 and 4-B1 are independent of 1-2 and can run
beside them. B2 after W1 (it needs the same covariance). Nothing here was requested to start.

## 1. The oracle test

Purpose: the ceiling of the matcher thread, with the filter side built once and the matches coming from a file.
The file is made offline but **causally**: every pair is chosen by a rule that uses only what the filter knew at the
query frame, and its matches are handed to the filter a fixed number of frames after the query image.

### 1.0 Before any code: do the matches say something the filter does not know? [reading; nothing run]

The Focused check measured the matches against the SLAM Dunk batch. The same evaluation against **our causal
trajectory** tells how much a match would move the filter: where a pair's matches fit the filter's own relative pose
as well as they fit the reference, the pair carries no correction.

- Script `out/jobs/llr_innov.py` (new; `llr_eval.py` with the reference replaced): poses from
  `out/srif/sequence_4_11_S4K.txt`, `_S4K2.txt`, `sequence_4_10_S4K*.txt` (t in s, quaternion w x y z, imu-right; the
  0.5 s grid of the check falls on the filter's frames: frame f = left image 2 f [measured: the log's frames and
  the trajectory's stamps]). Matches: `out/jobs/llr_loma/<seq>/matches/` (kept).
- Per pair class (2, 5, 10 s, returns): (a) share of the reference inliers that pass a gate of 2 / 3 / 4 px
  against the filter's poses: the acceptance of the gate of 1.3; (b) the 5-parameter correction of the relative pose
  fitted to the inliers (`refine` of `llr_eval.py`: rotation and translation direction), once from the filter's pose
  and once from the batch's: size of the correction against its formal sigma (from the fit's normal matrix).
- **Go**: the filter's relative rotation or translation direction disagrees with the fit by more than about twice
  the fit's sigma on a clear share of the pairs of some class (expected first at the returns, median gap 13 s), or
  the filter-to-fit disagreement is clearly larger than the batch-to-fit one. **No go for a class**: disagreement at
  the level of the fit's sigma: those pairs would bring only noise at 0.8 px. If no class passes, steps 1.1-2 stop
  here and the report says so.
- Limits: K's trajectory files hold poses, not the camera states it estimated (factory extrinsics would be used, or
  the final values of the log); a daytime K trajectory of sequence_2_11 was not located [not determined].
- Numbers to hold against it [measured]: K's own summary on 4_11 gives 0.11 m and 0.18 deg error per 5 s window
  against the pseudo ground truth (`out/srif/sequence_4_11_NTB.run`); a pair with 400 inliers at 1 px determines a
  relative rotation to ~0.01-0.02 deg [reading: 1 px / 241.6 px / sqrt(N), geometry ignored]. If the 0.18 deg is the
  filter's and not the ground truth's noise, there is an order of magnitude to gain; 1.0 measures which.

### 1.1 Which pairs, and how the match file is made

Schedule (fixed by frame number, so that both rounding samples and the oracle use the same pairs):

- **Query rigs**: every 25th filter frame (2.5 s at 10 Hz), both SLAM images, 2048 key points each (the check's
  setting).
- **Chain pairs**: the query against the previous 3 query rigs (2.5, 5, 7.5 s): the classes "2 s / 5 s / 10 s" of
  the check, 718-946 / 362-374 / 126-169 inliers per rig pair at night [measured]. All four camera combinations
  whose predicted overlap is above 10 %; in the first version all four.
- **Stereo**: left against right of every query rig (261-310 inliers at night [measured]).
- **Return pairs**: the query against former query rigs that are not in the chain, at most 2 per query: within 5 m,
  predicted view overlap of at least 30 % for some camera combination, at least 8 s older, nearest in viewing
  direction first. In the oracle these candidates are taken from a previous K run of the same recording, with a
  wider net (10 m, 10 % overlap), and the filter picks among them at run time with its own poses (1.2 d); a
  candidate the filter wants and the file does not hold is counted. The check's returns (back within 2 m and
  20 deg, gap 3-40 s) gave 1250-1350 inliers; random pairs 30 s and 18 m apart gave 3-4 [measured]: hence the 5 m.
- Not in the first version: the blur-driven choice of the query frame (step 4 B1c), an early query after a large
  turn.

Making the file: `out/jobs/llr_plan.py` extended to this schedule (frames from the filter's frame list, not the
0.5 s grid), `llr_loma.sh` as it is (the loop-closure session's CLI, read only, engine cache copied), a new
`llr_mrfile.py` that writes one text file per recording:

    Q <query frame> <n partners>
    P <partner frame> <camera of partner> <camera of query> <n>
    <index in partner> <x y in partner> <index in query> <x y in query> <confidence>     (n lines)
    S <frame> <n>  /  <index left> <x y> <index right> <x y> <confidence>                 (stereo of that frame)

Pixels as LoMa gives them (raw fisheye, first pixel centre at 0,0). Key-point indices are kept: they are what
chains a point from one query to the next. Volume: ~450 queries per recording, ~900 images, ~8000 pairs: about
2.5 min of extraction and 8 min of matching per recording with the CLI as run in the check (0.157 s per image,
63 ms per pair [measured]); 9 recordings ~1.7 h of GPU.

### 1.2 How the matches enter the filter: what exists, what is missing

What exists [reading of the code]:

- Observations are attached to the **newest frame only**: `add_frame` (optimize.rs:468) takes `obs_in` (the corner
  tracks of the tracks file, `io.rs`), appends the front end's (`photo_track`, :558), creates a point hosted in the
  newest frame for an unknown identifier (:613-631) and treats a known one hosted in a keyrig as a re-observation
  (:646-652, `hist_seen_again`).
- The external observation input is the replay of an observation log **instead of** the tracks file's
  observations and without the front end (`srif real <tracks> <obs file>`, io.rs:243-284: lines `frame id cam px py
  kind`, kinds 0-2 with weights `WCORN`, `WPH`, `WMAP`; pixels through `PHCAL`). Used for replays
  (`out/jobs/gen_replay.sh`). The default runs write that log (`OBSLOG`, photo/mod.rs:660: kind 0 below `ph.id0`, 2
  for re-acquired points, 1 otherwise).
- A point lives across a gap only if it has rows: an identifier seen again within `GAPMAX` frames is the same point
  (io.rs:297), but a point seen in one frame and one camera is not admitted (`PROB=3`: three frames, or stereo;
  slide.rs:587-606), is not mature (`mature`, points.rs:337: depth sigma below 20 % of the inverse distance) and
  loses its raw observation when its frame is eliminated.
- Keyrigs: a keyframe that leaves becomes a `HistRig` (6 dense columns) when `hist_wants` says so (hist.rs:848: a
  keyframe, at least `HISTMINP` anchored points, no keyrig of its yaw cell standing); points are anchored from the
  keyframe's own stored observations (`hist_anchor_k`, hist.rs:418, rows on the point and the calibration);
  `hist_manage` (:975) removes rigs by age, distance, emptiness and count, and removes keyrig points whose
  photometric template is gone (:983-989).

**So the replay input cannot carry the oracle** [reading]: a LoMa correspondence is two observations 2.5-10 s
apart, mostly in one camera each; in the replay path the first one creates a point that dies with its frame, and
the second one creates a new point. Only stereo-anchored points nearer than ~4 m (LoMa at 0.8-1 px on an 11 cm
baseline, 20 % rule) would survive. The missing piece is the one the thread needs anyway: **a point anchored in a
retained rig from a pixel, and observations delivered late**. The oracle therefore builds the filter side of step 2
and feeds it from the file.

What is added (all behind `MR=1`; names are proposals):

a. **Matcher rigs** (`hist.rs`, `slide.rs`, `points.rs`). A query frame is marked (`Fr::mrig`), forced to be a
   keyframe when it is classified (slide.rs:1181-1189), and adopted as a keyrig when it leaves whatever its points and
   its cell (`hist_wants` :848-861 returns true; `HistRig::mrig`). It hosts the points made from its key points. In
   `hist_manage`: the newest `MRCHAIN` matcher rigs are kept; an older one stays as an ordinary keyrig when no
   matcher rig of its cell stands within `HISTRAD` (the existing cell rule, among matcher rigs), until `HISTAGE` /
   `HISTFAR`; otherwise `hist_drop` (:950). The removal of points without a template (:983) must skip matcher
   points. Budget: `HISTN` + `MRCHAIN` rigs.
b. **Late delivery to the query frame** (`optimize.rs`). The matches of query frame C are handed over at the start
   of `add_frame` of frame C + `MRDELAY` (4). At 10 Hz with `NR=5` frame C is then still one of the newest five
   frames, raw and not yet classified [reading of slide.rs:1163-1175], so its observations can simply be attached.
   The block of `add_frame` that attaches observations to a frame (:571-655: intrinsics entries `intr_new`
   calx.rs:426, row-time entries `pls_new` pls.rs:612, `f.ids`, new points, re-observations) is made a function
   `attach_obs(frame index, &[Ob])` used for the newest frame and for C. If `MRDELAY` is 5 or more the raw window
   is kept one frame longer through `nr_now` (brk.rs:165, the mechanism of `INITSTEP`).
c. **A new point anchored in a rig from a pixel** (`hist.rs`, new `hist_anchor_px`, modelled on `hist_anchor_k`
   :418-560 with `rigs[slot].fr.x` in place of `fr[ki].x`). Input: the pixel of the key point in the partner rig,
   its stereo partner pixel if the rig's stereo match has one, sigma. Rows on the point and the calibration columns
   (as `HISTCALC=1`): two bearing rows per pixel; inverse distance from the stereo pair, or for one camera a weak
   prior (`MRRHOSD`, relative) around the two-view value from the match and the filter's poses. The point is hosted
   in the partner rig (`Pt::hh`), in its body chart (`Pt::bc`), admitted and mature because it has rows. Its
   identifier comes from the front end's allocator (identifiers index `last_fr`); a set marks matcher points (kind
   3 in `OBSLOG` and `PLSLOG`; the replay reader io.rs:272 and the writer mod.rs:660 learn kind 3 with weight `WMR`).
d. **The observation in C**: an ordinary `Ob` on the point (`w = SIGPX / MRSIG`), through b. A key point of C that
   matched a point-bearing key point of a chain rig extends that point: the next query observes it again by index,
   without matching the oldest rig again. A point hosted in rig P is thus observed from C, C', C'' while P stands.
e. **Selection of return partners at run time** (`hist.rs`, new): among the standing matcher rigs outside the
   chain, by the rule of 1.1 evaluated with the filter's poses at the query frame.
f. **Match source** (`mr.rs`, new): `MRSRC=file:<path>` reads the file of 1.1; step 2 adds `proc:`.

Row time by day [reading]: the anchor pixels of a rig would need the parasitic-light shift of that frame (as
`HISTPLS` does for stored observations). First version without it: inactive at night (0.004 px [measured]), 0.04-
0.25 px by day against a sigma of 0.8 px. Flagged for the daytime check.

Not supported and avoided on purpose [reading]: an observation whose observer is a rig (the reference lists
`Ref {fi, oi}` address window frames, slide.rs:580), and the elimination of a keyframe that is not the oldest frame
(`elim_frame(0, true)` is hard-wired, slide.rs:1221, 1247). The design needs neither as long as the matches arrive
while C is in the raw window.

### 1.3 Sigma, gates, outliers

- **Sigma**: `MRSIG` 0.9 px per axis per key point (measured ~0.8 px at night, 0.5-0.6 by day, from transverse
  residuals of 1.0-1.3 and 0.75 px per match); Huber as everywhere (`HUBER` 1.5). Runs at 0.7 and 1.2 as the
  sensitivity. Checked after the fact: the whitened residuals of kind 3 in `PLSLOG` should have sigma 1.
- **Gate against the filter's prediction, per match, before anything enters** (`mr.rs`): the test of the Focused
  check with the filter's poses and calibration at delivery: the ray seen in C within `MRGATE` (3 px) of the
  segment the partner's ray maps to for depths 0.3 m to infinity; for a stereo-anchored point within `MRGATE` of its
  predicted pixel when its depth sigma is below 20 %. First version with fixed gates; the gate from the filter's
  covariance of the two poses (two triangular solves on the dense factor for 12 columns) is the refinement if 1.0
  shows the fixed gate cutting true matches after long gaps.
- **Per camera pair**: at least `MRMIN` gate inliers, 20 for chain pairs and stereo, **50 for return pairs**
  (`MRMINH`; the loop-closure session finds revisit pairs with fewer than ~50 two-view inliers mostly false
  [measured by that session, by day, against RANSAC poses]; at 2-10 s with the filter's prior my check has 78-100 %
  of the rig pairs above 20 and no sign of false pairs, but its test was one-dimensional); inlier share at least
  `MRRATIO` 0.3 (the check: 0.57-0.66 at 2 s at night).
- **Agreement with the filter's rotation**: the 5-parameter correction fitted to the gate inliers must be below
  `MRROT` (0.5 deg) in rotation; a pair that is self-consistent about another pose (repeated paving, the
  loop-closure session's 108 deg case) fails here. The correction is logged: it is the innovation of 1.0, now
  causal.
- **Spread and number**: at most `MRMAXP` (150) points per rig pair, taken by confidence over a 6 x 4 grid of each
  image, at least 3 occupied cells.
- **In the filter**: the residual gate after the solve (`GATE` 3.5, optimize.rs:729-752) with no exemption for
  matcher points (`HISTGATE` applies to photometric keyrig points only), and the existing rule that drops a track
  after 3 gated observations.
- Counted per run: queries, pairs tried / accepted by class, matches offered / gated before / gated in the filter,
  points made, stereo-anchored share, return candidates missing from the file.

### 1.4 The three compatibility checks (before the first run)

1. **Pixel convention.** LoMa's CSV has the first pixel centre at (0, 0); the loop-closure session unprojects it with
   the factory model unchanged. `srif` unprojects observation pixels with `PHCAL` (`Kb::unproj`, io.rs:278) and
   samples images at integer = pixel centre [not verified: `photo/img.rs` to be read for the bilinear sampler].
   Test without the estimator: the corner tracks of the filter's log (`PLSLOG` kind 0, pixels in our convention)
   against LoMa key points of the same image: the median offset of mutual nearest neighbours within 2 px must be
   (0, 0) and not (+-0.5, +-0.5). The data are on disk (`out/s4_diag/*.plslog`, `llr_loma/<seq>/matches`).
2. **Frame alignment.** Filter frame f = left image 2 f on 4_11 [measured]; to assert in `llr_plan.py` for every
   recording from the tracks file's frame times (a recording whose tracks start later, `START`, shifts it). The
   right image is the one within 2 ms of the left stamp (13-25 us in the check).
3. **Together with the online front end.** The matcher observations are a third source beside the tracks file and
   `photo_track`; they do not go through `io.rs` at all (1.2 b-d). To check: identifiers (allocator shared with the
   front end, `ph.id0` logic at mod.rs:660 and track.rs:1282 extended by the matcher set), `OBSLOG` / `PLSLOG`
   writers with kind 3, the keyrig point removal (hist.rs:983), `REACQ` / `HIST` front-end searches skipping matcher
   points (they have no template). With `MR=1` and an empty match file the run must equal `MR=0` bit for bit.

Unit tests: Jacobians of `hist_anchor_px` rows and of an observation of such a point against central differences
(as `hist::tests::keyrig_jacobians`); the simulation `srif spin` (histsim.rs) with matcher observations made from
the simulated points (1 px noise, 2.5 s schedule, 4-frame delay): the heading across turns and the consistency
(NEES) must not degrade against `HIST=1` alone. The simulation is where a wrong linearization of delayed factors
would show [reading].

### 1.5 Recordings, measures, and what justifies step 2

| set | recordings | runs | measure |
|---|---|---|---|
| night training | sequence_4_10, 4_11 | 2 rounding samples each (second `ROWCHUNKS=0`) | official score; K has 81.1 / 89.0 and 79.8 / 83.0, mean 83.2 [measured] |
| dark test | 4_3, 4_5, 4_2 (`RESTPH=1`), 4_6, 4_7 | 2 samples | path error against the SLAM Dunk batch (`out/jobs/s4_path.py`); blind below ~1 m on 4_2, 4_3, 4_5 |
| daytime | sequence_2_11, 1_20 | 2 samples | official score; no loss above the sample spread |

Arms (each on the night training pair first; the rest only for the arm that is kept): K; K + `MR` chain only; + stereo
anchors off; + returns; `MRSIG` 0.7 / 1.2; `MRDELAY` 0 (what the latency costs); `MRCHAIN` 1 (2.5 s links only).
About 60 runs of 12-15 min.

Decision [reading]: the default's samples differ by 3 and 8 points, so one run says nothing.

- **Build step 2** if the mean of the four night training scores rises by 3 or more over K's (83.2 -> 86+) and the
  path error is not worse on at least 4 of the 5 dark test recordings, with no daytime loss beyond 2 points.
- **Stop** if the mean moves by less than 1 in every arm: then long-range matches do not help this filter at night
  and the thread is not worth its cost for accuracy (1.0 should have predicted this).
- In between: run the kept arm on the daytime set first (twice the yield, 0.55 px), and decide on both.
- Whatever the score, report: observations per query that entered, share gated, whitened residual sigma, the
  rotation corrections of 1.3, heading drift against the batch, the 5 s window error.

Risks [reading]: (i) FEJ: delayed factors on rigs whose prior rows were linearized earlier; the keyrigs already do
this and score well, but the matcher adds many more such factors (simulation first). (ii) False matches along the
epipolar line pass every gate before the filter. (iii) Cost: 6 columns per matcher rig (+22 % time for ~6 rigs
[measured for keyrigs]); `MRCHAIN=3` adds ~12 %. (iv) The oracle's return candidates come from another run's
trajectory; mismatches are counted, not hidden.

## 2. The sporadic matcher thread

Built only after 1.5 says so. The filter side is that of step 1; this step replaces the file by a live process and
adds the live choice of partners.

### 2.1 Who gets the detector and descriptor, and when

- **Every query rig, at its own time, both cameras**: 2 x ~105 ms [measured by the loop-closure session: detector
  13.0, descriptor 89.6, resize 14 ms per SLAM image, TensorRT FP16, RTX 2080 Ti]. Nothing else is ever extracted.
- The features stay in the matcher process, keyed by frame and camera, for as long as the filter keeps that rig
  (chain or keyrig); the filter tells the process which rigs it dropped. With `MRCHAIN=3` and up to `HISTN` rigs:
  at most ~11 rigs x 2 images x ~1 MB.
- So **the candidate set always has features**: the persistent keyframe is the previous query rig, and the
  historical frames eligible as partners are the former query rigs that the keyrig rule kept. An ordinary keyrig
  (adopted by the photometric rule from a frame that was never a query) is not a partner: no detector was run on
  it, as the user's constraint asks.
- Trigger of a query (causal, one decision per frame): frames since the last query at least `MRSTEP` (20) and
  predicted blur of this frame below `MRBLUR` (1.5 px), or frames since the last query equal to `MRSTEPMAX` (30).
  Cadence 2-3 s, sharper frames preferred. (The oracle used a fixed 25; the trigger is an arm of step 2.)

### 2.2 The persistent keyframe and the choice of the historical frame

- **Persistent keyframe** = the last query rig, kept as a matcher rig (1.2 a): 6 dense columns, its velocity and
  biases eliminated as for any keyrig, alive at least until the next query's matches have been delivered and, with
  `MRCHAIN=3`, for three queries. What changes in the machinery of `report/reacquisition.md`: adoption forced for
  query frames; a protected lifetime; points anchored from pixels handed in later instead of from the keyframe's
  stored observations; no template requirement; no gate exemption.
- **Best historical frame** (hist.rs, the function of 1.2 e), among standing matcher rigs outside the chain. Score
  = expected inliers [reading, table from the Focused check's measurements]:
  - geometry from the filter's poses: baseline at most 5 m; for each camera combination the share of a 6 x 4 grid of
    rays of the query camera that falls inside the partner camera's image for points at 5 m, 20 m and infinity, both
    ways; at least 30 % for the best combination. The yaw cells (`HISTCELL`) serve as the cheap first cut: cells
    more than two apart cannot overlap in any combination (the cameras are 75 deg apart, each ~140 deg wide across
    [reading; to be replaced by the grid test's own numbers]);
  - expected yield: by rotation between the rigs (at 2 s: 1160-1230 inliers below 30 deg, 350-560 at 60-120 deg) and
    by the larger predicted blur of the two frames (685 / 414 / 448 / 173 for < 1 / 1-2 / 2-4 / > 4 px on 4_11)
    [measured]; a rig whose own frame had more than 4 px of blur is a poor partner for ever;
  - value: among partners of similar expected yield the older rig first (it spans more: the rule of the keyrigs),
    then the one not matched for longest.
  At most `MRHISTN` (1) historical rig per query, its 2 best camera combinations.

### 2.3 How and when the matches enter

As 1.2 b-d: at frame C + `MRDELAY`, as observations in C of points hosted on the partner rigs; new points from
matched key points that have no point yet; depth from the partner rig's stereo match where it exists (at night
261-310 stereo inliers per rig [measured], against 4 % of our own new points with a stereo depth), else the
two-view value with a weak prior. C itself becomes the next persistent keyframe when it leaves the window.

### 2.4 Threads and synchronisation

- **Matcher process**, resident, sessions open (a few lines of Python ONNX Runtime with the TensorRT provider, as
  the loop-closure session's `experiment/bench_networks.py`; engine cache of our own; first build ~4 min, start
  ~10 s with the cache [measured by that session]). Not linked into `srif`: the estimator builds offline with its
  own toolchain and no new crate has been added so far; a process with a pipe keeps it so.
- **Client thread in the filter** (`mr.rs`; `std::thread` and `mpsc` as the observation-log writer, photo/mod.rs:680,
  and the image pre-decoder, photo/track.rs:463). At a query the filter loop sends: frame number, the two raw
  640 x 480 images (it has them for the front end), the partner list with camera combinations (chosen from the
  poses of that moment), the rigs dropped since. The reply: the lists of 1.1.
- **Determinism**: delivery at frame C + `MRDELAY`, never "when ready". `MRWAIT=1` (recordings processed off-line,
  the mode of every evaluation): the filter loop waits for the reply at that frame, so the result does not depend on
  the machine's load or on running faster than real time. `MRWAIT=0` (live): a reply that is late is dropped and
  counted; C is then adopted as a rig anyway (it is still the next persistent keyframe).
- The gates of 1.3 run in the client thread on the poses sent with the request plus the motion since (the filter
  re-tests at delivery with the current estimates; cheap).

### 2.5 Budget [measured figures of the loop-closure session; sums are mine]

| per query | time |
|---|---|
| extraction, 2 images | 0.21 s |
| stereo + chain (3 rigs x up to 4 combinations) + 1 historical rig (2 combinations): up to 15 pairs, ~9 after the overlap cut | 0.12-0.20 s on the TensorRT matcher (13.4 ms per pair); 0.5-0.8 s on the CUDA path (52 ms) |
| transfer, gates | ~0.02 s [reading] |
| total | 0.35-0.45 s with the TensorRT matcher: `MRDELAY` 4-5 frames; the CUDA matcher needs 8-10 frames, i.e. a longer raw window |

GPU: 2.2-2.4 GB, busy ~15 % of the time at a 2.5 s cadence. CPU: the resize (14 ms per image) and the gates, one
thread, outside the filter's 4. Filter: ~+4 % of its time per standing matcher rig [measured for keyrigs: +22 %
for ~6], a few hundred observations per query against ~800 per frame. To measure, not assumed: the TensorRT
matcher was checked on one pair only (134 against 139 matches [measured by that session]).

### 2.6 Failure modes

| failure | what happens |
|---|---|
| no match (dark, smeared, texture-less) | nothing delivered; C still becomes the persistent keyframe; counted. A query frame above ~4 px of blur gives a third of the yield [measured]: the trigger avoids it |
| false pair on repeated structure | per-pair minimum, inlier share, rotation agreement with the filter (1.3), then the filter's gate; what survives all four is the residual risk, to be looked for in the runs as jumps at delivery frames |
| latency spike | `MRWAIT=0`: dropped and counted; `MRWAIT=1`: the run waits. The engine must be built before the run |
| the process dies | the client marks the source dead, the filter continues as `MR=0` with the rigs it has; logged |
| GPU shared with another job | times double (seen in the check: 0.157 s per image all-in); live mode needs `MRDELAY` chosen for it |
| many rigs after a long stand-still | bounded by `HISTN` + `MRCHAIN`; the cell rule keeps one per direction |

### 2.7 Switches (all off / inert by default)

| switch | default | |
|---|---|---|
| `MR` | 0 | 1: matcher rigs and matcher observations |
| `MRSRC` | none | `file:<path>` (oracle), `proc:<command>` (resident process) |
| `MRSTEP`, `MRSTEPMAX`, `MRBLUR` | 25, 25, 0 | query trigger (the oracle's fixed schedule); step 2 arm: 20, 30, 1.5 |
| `MRDELAY`, `MRWAIT` | 4, 1 | frames from the query image to the delivery; wait or drop |
| `MRCHAIN`, `MRHISTN` | 3, 1 | previous query rigs matched; historical rigs per query |
| `MRSTEREO`, `MRRHOSD` | 1, 1.0 | stereo anchors; relative sigma of the inverse distance of a one-camera anchor |
| `MRSIG` | 0.9 | px per axis |
| `MRGATE`, `MRMIN`, `MRMINH`, `MRRATIO`, `MRROT`, `MRMAXP` | 3, 20, 50, 0.3, 0.5, 150 | 1.3 |
| `MRLOG` | none | one line per query, pair and delivery |

### 2.8 Tests, in order

1. Oracle replay (step 1).
2. Process against file: the live process on the oracle's schedule must return the same matches as the file made
   with the CLI (same graphs, same engine): same observations, hence the same trajectory bit for bit with
   `MRWAIT=1`. Any difference is a preprocessing difference (resize filter, grey to three channels) to remove.
3. Latency: p50 / p95 / p99 of the reply time with the filter running on 4 threads, on 4_11 and a daytime
   recording; share of replies later than `MRDELAY`.
4. Live choice of partners and the blur trigger against the oracle's fixed schedule: the night training pair, two
   samples, then the dark test set.
5. `MRWAIT=0` with the measured drop rate: score within the sample spread of `MRWAIT=1`.

Effort [reading]: process and protocol 1.5 days, client and waits 1 day, partner choice and trigger 1 day, tests
1-2 days.

## 3. Weights

What the night measurements say [measured, `nt_status.txt`, research report 2.2]: noise 5 (3.4-6.0) in the front
end's square-root units at gain 15, shot-noise dominated; the test "correlation at least 0.75" is a test "contrast
at least twice the noise" (the correct-match correlation is sqrt((1 - s^2/c_t^2)(1 - s^2/c_i^2))); 52 % of the
losses are patches below it; every observation that passes is weighted as 0.3 px; three ways of letting more
through with that weight lost accuracy (-4 points; a divergence in the first 20 s; -9 points).

What the code has [reading]: the alignment returns the patch's gradient matrix `AlignOut::h` at level 0 per unit
intensity variance, with the gradient-noise floor already taken from its eigenvalues (photo/align.rs:563-633), and
its rms residual (`rms`); `sqrt_info(h, PHSIG, PHMIN)` (:637) makes the 2 x 2 square-root information with the
position sigma floored at `PHMIN`; it is used only as a rejection (`.norm() < 1e-3`, photo/track.rs:211, 335), and
the observation gets the scalar `PHW` (:218). `PHSIG` is 10, twice the measured night noise. `core_night` gives an
observation a rank-one directional whitening `w (I - k d d')` (points.rs:27-60, used in linearize.rs:521 and
points.rs:490; the four-lane model `obs4.rs` is bypassed while any is set): **any symmetric 2 x 2 weight with
eigenvalues s1 >= s2 is exactly w = s1, d = the eigenvector of s2, k = 1 - s2/s1**, so the information weight
needs no new arithmetic in the estimator.

Stages; each must pass before the next starts:

**W0. The noise in the units of the weight** (no estimator change): the noise s as a function of gain by day and at
dusk (`out/jobs/nt_noise.py` on still frames of a daytime and a dim recording; at night 5 is measured), and `h`
added to the alignment log (`NTZLOG`, core_night photo/night.rs: three more numbers per alignment). From one logged
run each of 4_11 and 2_11: the predicted covariance of each accepted alignment, Sigma = sigma_0^2 I + 2 s^2 h^-1
(template and image noise; sigma_0 a floor for what is not noise, to be fitted, ~0.2 px), against the residuals the
filter ends with (`PLSLOG`, as `out/jobs/nt_dirres.py` did for blur), in classes of predicted sigma along the two
eigen-directions. **Proceed if** the residual sigma follows the predicted one (slope 0.7-1.3 over the classes) at
night; if it is flat, the gradient matrix does not predict the error of the survivors and W1 has nothing to
offer: stop, keep the scalar.

**W1. Information weights, admission unchanged** (`PHWINFO=1`): photo/track.rs:211-218 (and :335, the stereo
observation; core_gen :266, :426, :1577): `o.w, o.k, o.d` from Sigma above, capped so that no observation is
heavier than today (sigma at least `SIGPX / PHW`) in the first version. To port from core_night: the `Ob` fields and
their uses; to check: the places where the weight is still a scalar for the intrinsics blocks (listed by the RGB
agent for core_rgb: linearize.rs ~850, slide.rs ~343-360, hist.rs 513, optimize.rs 596 / 816, the GPU stores),
since the default profile has the focal lengths as states. **Must show**: whitened residuals with sigma 1 +- 0.2 in
every class of W0; score not below K (mean of the four night runs within 1 point; 2_11 and 1_20 not worse); time per
frame known (the scalar path replaces the four-lane one). Expected gain by itself: none to small [reading]: the
survivors are the good patches. It is the condition for W2.

**W2. The noise test in place of the fixed 0.75 at high gain** (`PHZNOISE=1`, from gain `NTZG` 8; with W1): accept
an alignment when (a) its residual is what noise explains: n rms^2 / (2 s^2) below the 99 % point of chi-square
with n - 4 degrees of freedom (25 pixels, mean, gain and position fitted); (b) its predicted sigma along the
better direction is below `PHSIGMAX` (1 px); (c) the correlation is above a floor of 0.5. A patch that is
informative along one direction only enters with k near 1 (an edge measures across itself). Not active before the
start phase is over (`t - t_first` at least 20 s): the divergence of `NTZN=0.2` began in the first 20 s [measured;
its cause not analysed]. **Must show**, in this order: 300 s screens on 4_11, 4_10, 4_3 and 4_2 (`RESTPH=1`) without
divergence (speed below 2 m/s at frame 200, the mark `NTZN` failed); whitened residuals of the newly admitted
alignments (contrast 1.5-2 times the noise) at sigma 1 +- 0.3; then the four night runs: mean not below K - 1 to go
on, above K + 2 to adopt; then the dark test set and the two daytime recordings (the switch does not act by day).

**W3. Admission at creation and survival of weak points** (`PHCANDINFO=1`): candidates chosen by the predicted
sigma of their patch (smallest eigenvalue of h / 2 s^2) instead of the gradient threshold; this is where the
"rescues 46 % of the lost matches" count [measured] would be cashed in. Only if W2 is adopted. Same tests.

How LoMa observations get their weights [reading]: a scalar `MRSIG` per key point at first (0.9 px; measured 0.8
at night, 0.5-0.6 by day), isotropic: the transverse residual is all that was measured, the along-epipolar
precision is [not determined]. Then, from the logs of the oracle runs and the match files, without new runs: the
residual against LoMa's confidence, against the predicted blur of the two frames, against the distance from the
image centre; a table sigma(confidence, blur) replaces the scalar if the residual varies by more than ~30 % across
it. Both kinds of weight end in the same `Ob` fields.

Risks [reading]: W1 changes every photometric weight, so every tuned constant downstream (gate 3.5, Huber 1.5,
`MATSIG`) meets other numbers: hence the cap in the first version. The noise by day is not measured. A weight that
is right on average but wrong for outliers makes the gate the last defence: watch the gated share.

Effort [reading]: W0 1 day; W1 2 days (port, scalar-weight sites, bit checks off) + runs; W2 1-2 days + runs; W3 1 day.

## 4. Blur

What the data say so far [measured unless marked]:

- Weights by blur do not separate from the sample spread: K 83.2 (four runs), isotropic fitted 84.6, directional
  fitted 79.6, directional physical 86.8 (two runs), blur-relaxed threshold 85.0 (two runs); three of five
  variants gain on one recording and lose on the other.
- The residuals of surviving alignments are directional: 0.21 -> 0.50 px along the predicted motion and 0.31 px
  across at 7 px of smear; fitted against b^2/12 the coefficients are 0.059 and 0.015: 17 times less than a
  position spread uniformly along the streak (the published planning model, Wu et al. 2022 [documented]). On the
  RGB camera the residuals are flat to ~4 px and then grow like 1 + (b / 5-6 px)^2.
- Blur raises the correlation losses from 19.5 % to 30 %: at most 22 % of the night's losses are its doing.
- LoMa's yield falls by a factor 2-4 above 4 px of smear and keeps at least 20 inliers on 84-88 % of the pairs.
- [reading] An alignment locates the centre of a symmetric smear; what blur costs it is gradient along the motion
  and the mismatch with a differently smeared template.

Order, with the test of each:

**B1. References chosen by predicted blur** (cheapest; no model). The smear at the image centre is known before
the image is used: rate perpendicular to the optical axis x exposure x 241.6 px (the per-frame number of
`out/s4_light/<seq>_frames.csv`; in the estimator the per-observation value exists in core_night, pls.rs:684).
(a) `PHBMAX` (off; arm 2 px): no new photometric point in a frame above it unless fewer than half of `PHN` points
are tracked (photo/track.rs, the new-point part of `track`, :407 on). (b) `HISTBMAX`: a keyframe above it is not
adopted as a keyrig while a sharper one of the same cell can be expected (hist.rs:848). (c) `MRBLUR`: the query
trigger of 2.1. **Tests**: how often a frame below 1.5 px comes within 1 s at night (from the frames files; not
measured yet); point life and correlation losses by the blur of the frame the template was made in (`NTZLOG` with
the host's blur added); then the four night runs. Expected: small; decided on the losses of templates made in
smeared frames: if those are not higher than for sharp ones, drop (a).

**B2. Cross-blur of the reference with the gyroscope kernel** (`PHXBLUR=1`). Neither patch is sharp: the template
carries the host frame's kernel k_h, the image the current one k_t. Compare template * k_t with image * k_h: the
same total smear on both sides, no deconvolution, less noise. In `photo/align.rs`: `make_template` (:46) keeps a
margin around the 5 x 5 patch (ceil(b_max / 2) + 1 pixels, b_max 8 px) and the host's smear vector; a variant of
`linearize_at` (:195, with its AVX2 sums at :292 and :426) samples the stored patch along the target's smear vector (n = ceil(b) + 1 <= 5 points,
once per point, frame and level) and the image along the host's vector mapped through the warp, gradients
likewise; used only when the two smear vectors differ by more than 0.75 px, else the plain path (bit-identical
below the threshold and with the switch off). The smear vector per point: gyroscope rate at the stamp through the
projection (and the velocity over the depth for a point with a known distance) x exposure, as core_night computes
for its directional weight. Cost [reading]: ~0.5 M bilinear samples per frame at night, 1-2 ms with the AVX2
sampler. **Tests, in this order**: a unit test (a texture smeared with two different kernels aligns without bias,
below 0.02 px, beside `aligns_a_shifted_blob`); on 3000 frames of 4_11 with `NTZLOG`: the loss rate in the classes
above 2 px must come down by at least a third of its excess over the 19.5 % of the sharp class, and the
along-motion residual at > 4 px from 0.50 towards 0.31 px, else stop; only then the four night runs and the dark
test set. Ceiling: 22 % of the correlation losses, and more surviving points have not meant a better estimate so
far: low expected gain in score, justified mainly as the model that makes the weights of step 3 right under blur.

**B3. The directional covariance, as what is left over.** With W1 the covariance comes from the gradient matrix
of the patches actually compared; after B2 that is the cross-blurred patch, whose gradients along the motion are
already reduced: the directional loss is in the weight without a blur parameter. Test: on the W1 + B2 log, fit the
remaining dependence of the whitened along / across residuals on b. If it is flat, no blur term is needed and the
streak model is retired; if not, the measured form (flat to about the patch width, then quadratic) is added to
Sigma along the motion with its fitted coefficient, as `NTBLURMODE=2` does today. For the corner tracks, which have
no gradient matrix (isotropic residuals, coefficient 0.02): the scalar model 2 of `NTBLURC` stays the only option.

Cheap completion of what is already there: the blur-weight arms with fewer than four night runs (directional
physical, blur-relaxed threshold) need 6 more runs to be comparable with the others; worth it only if step 3 is
not started.

Risks [reading]: B2's noise reduction changes the noise test of W2 (the averaged samples are correlated): the
degrees of freedom and s must follow the kernel. B1 (a) starves the front end in long turns: the guard is there for
that.

## 5. What I could not determine

- Whether the matches carry a correction the filter lacks (the point of 1.0): not computed.
- Whether a frame can take observations late while it is in the raw window without side effects in `intr_new`,
  `pls_new` and the reference lists: read, not tried. Whether `elim_frame` works for a keyframe that is not the
  oldest: not needed by the design, not verified.
- Whether core_gen's keyrig code is identical to core's in the parts named (same function names and positions seen;
  not diffed).
- The pixel convention of `srif`'s sampler (check 1.4.1), and the frame alignment on recordings other than 4_11.
- The predicted-overlap numbers of the camera pair by yaw difference; the cell cut of 2.2 is a guess until the grid
  test is written.
- How often a sharp frame is available within a second at night.
- The image noise by day in the front end's units; the along-epipolar precision of LoMa; whether its confidence
  predicts its error.
- The TensorRT matcher's agreement with the CUDA one beyond one pair (loop-closure session); the latency with the
  filter running.
- The effort figures are estimates.
