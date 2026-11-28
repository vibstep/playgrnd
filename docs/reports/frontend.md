# A photometric front end for the bracket estimator (2026-11-22)

The bracket estimator now makes its own image observations. With the corner tracks of the tracks file plus its own
photometric points it gives the same error per 5 s as with the observation logs of `fast.cpp` (XGA1) on R_01, R_02 and
R_03. The trajectory error (ATE) is the same on R_02 and higher on R_01 and R_03: that difference is the points seen
again after a long gap, which the logs contain and which the estimator, reading a log, keeps only when it knows from
the log that they return. The re-acquisition written here (off by default) does not recover it.

| | R_01_easy | R_02_easy | R_03_easy |
|---|---|---|---|
| corner tracks alone | 0.96 % (0.128 m) | 1.45 % (0.228 m) | 0.72 % (0.070 m) |
| corner tracks + own front end | 0.50 % (0.065 m) | 1.26 % (0.510 m) | 0.53 % (0.056 m) |
| reference: XGA1 logs | 0.52 % (0.044 m) | 1.30 % (0.518 m) | 0.53 % (0.038 m) |
| reference: XGA1 logs, `GAPMAX=30` | 0.52 % (0.073 m) | not run | 0.51 % (0.065 m) |

Error per 5 s window in % of the distance, ATE in brackets, one run each. Configuration of every row:
`CAL=r0r1 CALROT1=.3 POL=0 GATEMODE=1 GATE=3.5 GAPMAX=300 HOST=1 EARLY=1 NKIMU=1 FEJ=1 MATSIG=.2 NKF=1 LAT=30 SEL=0`.

## Files

| file | what |
|---|---|
| `brk_photo.inc` | the front end: members of `struct Brk` (port of `photo_members.inc`) |
| `brk_fe.cpp` | `brk.cpp` as it was at 20:01 (kept as `out/jobs/fe_base_brk.cpp`) with the hooks of `out/jobs/patch_fe.py` |
| `out/jobs/patch_fe.py` | `patch_fe.py <brk.cpp> [output]`: adds the hooks by exact-string replacement, each anchor asserted to occur once |
| `run_brk_fe.sh` | `run_brk.sh` with `BIN=./build/brk_fe`, the front-end settings of XG1, two threads, and the observation log |
| `out/jobs/fe_q.sh` | queue of `run_brk_fe.sh` lines, two at a time (`fe_*.txt`: the job files of this work) |
| `out/jobs/fe_stats.sh` | `tools/trackspan.py`, `tools/stereoshare.py` and the kinds of an observation log |

Build and run:

    SRC=brk_fe.cpp ./build_brk.sh brk_fe
    ./run_brk_fe.sh <tag> <seq> - [ENV=val ...]        # corner tracks + own points; writes out/lamaria/<seq>_brk_<tag>.obs
    ./run_brk_fe.sh <tag> <seq> - PHOTO=0 ...          # corner tracks alone
    ./run_brk_fe.sh <tag> <seq> XGA1 PHOTO=0 ...       # a log of fast.cpp, as run_brk.sh

## The hooks in brk.cpp

`patch_fe.py` makes six replacements, plus an optional seventh:

1. `#include <climits>` and `<future>` after `#include "photo.hpp"`.
2. `#include "brk_photo.inc"` in front of `addFrame`, whose observations argument is renamed `obsIn`.
3. In `addFrame`, in front of `nObsAll += obs.size();` (the state of the new frame is predicted, nothing is stored
   yet): `std::vector<Ob> obs = obsIn; if (photoMode) photoTrack(f, obs);`.
4. `main`: `e.photoSetup(stamp, lastFr)` in front of `e.wantCov = ...`.
5. `main`: `e.photoAfter();` after `e.addFrame(...)`, before the state is read and before `slide()`.
6. `main`: `e.photoDone();` with the final statistics.
7. Optional, in `elimScalar` (five small replacements, for `REKNOWN=1`, see "Points seen again"). If `elimScalar`
   has changed the script leaves this one out with a warning and the rest still applies.

Nothing is changed where points are erased: the estimator keeps a point that has rows while `lastFr[id]` says more
observations may come, and the front end owns that entry for its points (it appends to the `lastFr` vector of `main`:
`INT_MAX` while the template is tracked, the last frame seen once it is dropped). A point the estimator erases, or a
track it drops after `STRIKES` gates, ends in the front end at the next frame.

Checked on the version of `brk.cpp` of 21:00 (camera positions as calibration, 304 lines different from the base):
the script applies, the result compiles, and over the first 300 frames of R_01 with the configuration above it
writes the same observation log as `build/brk_fe` (tags FEt7 and FEt6; `PHRELIN=0` given explicitly, because that
check binary was compiled before the default changed). Nothing longer was run on the newer `brk.cpp`, and none of
its new options was tried with the front end. The check binary and its source were removed afterwards.

What the front end reads of the estimator: `fr`, `pt` (`Pt::f`, `Ra`, `ca`, `host`, `hi`, `hcam`, `moved`, `A`, `d`,
`lin`, `refs`, `sr`), `dead`, `Rc[]`, `tc[]` (the current estimates, not `d.Rc`), `d.cam`, `hostMode`, `bodyChart`,
`lift`, `K`, `LD`, `rhoMin`, `rhoMax`, `denseDelta()`, `mature()`, `optimize()`, `buildRefs()`. The world position of
a point is computed as `obsRes` does (`phWorld`); if the calibration model changes how `obsRes` places a point or a
camera, `phWorld` and `phProj` have to follow. The intrinsics are the factory ones of `PHCAL`, fixed.

## What was ported

| step | here (`brk_photo.inc`) | in `fast.cpp` (`photo_members.inc`) |
|---|---|---|
| images, pyramid, next frame decoded in the background | `photoTrack` | `photoTrack`, the same code |
| points on a grid in both cameras (`PHCAMS=2`, `PHN` each), corner test (`PHCORN`), far and unknown-depth caps (`PHFAR`, `PHMONO`), round robin over blocks | `photoTrack` | `photoTrack`, the same code |
| tracking by patch alignment from the predicted projection, warp of the patch from the host camera | `photoObs`, `phWarp`, `phProj`, `phWorld` | `photoObs`, `phWarp`, `phProj`, `worldHom` |
| search along the epipolar curve while the depth is unknown (`PHTRACE` frames) | `photoObs` | `photoObs` |
| stereo: the other camera's observation at creation (search along the epipolar curve, `PHSML` levels) and in every later frame (`PHSTEREO=1`) | `phStereoInit`, `photoObs` | `phStereoInit`, `photoObs` |
| depth from the stereo pair | the estimator's `initDepth` (two observations in the first frame) | `TRI=1` |
| cross-camera following (`PHXFOLLOW=1`) | `photoTrack`; allowed for a point that is `mature()` | `photoTrack`; for a point that has a prior |
| gating, strikes | the estimator's (`GATEMODE=1 GATE STRIKES`), nothing added | its own |
| sky (`SKYEL`, `SKYRHO`, `SKYAGE`) | `photoAfter`: the track is dropped (`dead`) and its raw observations removed | in `addFrame`, `killFeature` |
| realignment after the first solve (`PHRELIN`) | `photoRealign` + a second `optimize()`; off by default | on by default |
| host camera of a new point refreshed at the solved pose | `photoAfter` | `photoRefreshHost` |
| observation log (`OBSLOG=<file>`) | `photoAfter`: what the newest frame ends with after gating; kind 0 corner, 1 photometric, 2 found again | `logObs` (`OBSLOGALL=1`) |
| points seen again | `REACQ` (off by default), see below | landmark map `mapQuery` (`MAP=1`) |

Observations are `Ob{id, cam, z, w}` with `w = PHW` (1), `z` from the pixel as `main` converts the pixels of a log.
The corner tracks of the tracks file are an input as before (`PHOTO=2` leaves them out).

## Left out

- The 2x2 photometric weights (`Wm`) and the tighter weight of the host observation (`PHHOST`): scalar weight 1.
- Depth taken from the epipolar search (`PHTRD`): the search is done, the depth is left to `initDepth`.
- A gated observation of the other camera dropped alone (`PHOBSONLY`): the estimator's gate drops every observation
  of the point in that frame and counts a strike.
- `PHEXIT`, `PHREP`, `PHAGE`, `PHDORM`, the blur weight, the low-contrast test of corner observations, the debugging
  outputs (`PHDBG`, `PHDUMP`, `PHEPI`), the map log and the historical frames.
- The landmark map itself (frozen world positions, one per voxel, kept for the whole recording).

## Options added

Same names and defaults as `fast.cpp` unless noted: `PHOTO` (0 off, 1, 2), `PHDIR`, `PHCAL`, `PHARIA`, `PHTHMAX`,
`PHN`, `PHLEV`, `PHCELL`, `PHSTEREO`, `PHCAMS`, `PHXFOLLOW`, `PHSWARP`, `PHSIG`, `PHMIN`, `PHZ`, `PHMAXD`, `PHFLOOR`,
`PHGRAD`, `PHMAXR`, `PHR`, `PHGAMMA`, `PHTRACE`, `PHSML`, `PHCORN`, `PHFAR`, `PHMONO`, `PHNEARD`, `PHSZ`, `PHSU`,
`PHBLOCK`, `PHPRE`, `HOREL`, `SKYEL`, `SKYRHO`, `SKYAGE`, `OBSLOG`.

- `PHRELIN` (default 0 here, 1 in `fast.cpp`).
- `PHW` (1): weight of a photometric observation.
- `REACQ` (0): 1 search with a consensus offset, 2 plain alignment from the predicted place, 3 both. With it:
  `REMAX` (3000 points kept at most, the oldest go first), `REAGE` (20 frames lost before the search), `REAGE2` (3,
  before the plain alignment), `REN` (150 candidates per camera), `RER` (24 px), `REANG` (35 degrees), `REVOTES`
  (6), `REW` (1, weight), `REKNOWN` (0). `GAPMAX` is how long a lost point is kept.

`run_brk_fe.sh` sets what `run_lamaria.sh` sets for the raw recordings plus XG1:
`PHOTO=1 PHDIR=<seq>/raw PHMAXR=300 PHFAR=.2 PHN=250 PHMIN=.3 SKYEL=3 PHCORN=.1 PHSML=2 PHSTEREO=1 PHXFOLLOW=1 PHCAMS=2`.

## Results

One run each; 1446, 1483 and 1580 frames. FEf is the delivered binary `build/brk_fe`; FEb, the same configuration
on an earlier build, wrote the identical observation log on all three recordings (and identical positions on R_01,
the one compared), so the rows named FEb further down are the same runs.

Observations: what the frames end with after the estimator's gating (for XGA1 also the log as `fast.cpp` wrote it).
Track life: observation-weighted mean, plain mean in brackets (`tools/trackspan.py`, gap 300). Stereo share:
observations that are in a stereo pair (`tools/stereoshare.py`).

Outputs are `out/lamaria/<seq>_brk_<tag>.{txt,log,sum,rpe,obs}` with the tags FEa, FEb, FEc, FEf, FEx, FEy (all
three recordings), FEx30 (R_01, R_03), FEr and FEr5 (all three), FEr6 (R_01, R_03), FEr2, FEr3, FEr4, FEr7, FEr8
(R_01) and FEt5 to FEt7 (300 frames of R_01, started by hand); the job lines of the others are in
`out/jobs/fe_1.txt` to `fe_8.txt`.

| R_01_easy | error per 5 s | ATE | observations | track life | stereo share |
|---|---|---|---|---|---|
| corner tracks alone (FEc) | 0.96 % | 0.128 m | 178 467 | 2.28 s (0.70) | 18.8 % |
| own front end (FEf) | 0.50 % | 0.065 m | 1 082 684 | 3.90 s (1.13) | 44.1 % |
| own front end, `PHRELIN=1` (FEa) | 0.52 % | 0.065 m | 1 083 335 | 3.90 s (1.13) | 44.2 % |
| XGA1 (FEx) | 0.52 % | 0.044 m | 1 040 372 (log 1 232 537) | 4.88 s (1.29) (log 6.90 s (1.71)) | 44.1 % (log 43.4 %) |

| R_02_easy | error per 5 s | ATE | observations | track life | stereo share |
|---|---|---|---|---|---|
| corner tracks alone (FEc) | 1.45 % | 0.228 m | 188 296 | 2.96 s (0.51) | 10.7 % |
| own front end (FEf) | 1.26 % | 0.510 m | 1 060 093 | 4.15 s (0.76) | 43.7 % |
| own front end, `PHRELIN=1` (FEa) | 1.24 % | 0.499 m | 1 063 271 | 4.18 s (0.77) | 43.9 % |
| XGA1 (FEx) | 1.30 % | 0.518 m | 916 617 (log 1 112 071) | 3.78 s (0.66) (log 4.15 s (0.79)) | 43.4 % (log 45.2 %) |

| R_03_easy | error per 5 s | ATE | observations | track life | stereo share |
|---|---|---|---|---|---|
| corner tracks alone (FEc) | 0.72 % | 0.070 m | 215 534 | 0.93 s (0.27) | 13.0 % |
| own front end (FEf) | 0.53 % | 0.056 m | 1 022 935 | 1.41 s (0.35) | 33.6 % |
| own front end, `PHRELIN=1` (FEa) | 0.54 % | 0.056 m | 1 024 058 | 1.41 s (0.35) | 33.6 % |
| XGA1 (FEx) | 0.53 % | 0.038 m | 1 015 496 (log 1 168 987) | 1.65 s (0.40) (log 2.43 s (0.54)) | 35.4 % (log 36.3 %) |

Per frame the front end tracks 483 / 454 / 411 points and creates 35 / 48 / 90 (R_01 / R_02 / R_03); 30 / 16 / 15 %
of the new points have a stereo match at creation, 33 / 36 / 29 % of the tracked ones are seen by the other camera.
`fast.cpp` on R_01 (its log of the XGA1 run): 452 tracked, 48 new, 23.5 % and 37 %.

Time per frame, two threads. The FEf run and an XGA1 run (FEy, same results as FEx) of each recording went through
one queue of two runs at a time, with other work on the machine: own front end / XGA1 logs = 181 / 180 ms on R_01
(started together), 182 / 133 ms on R_02, 200 / 164 ms on R_03. Corner tracks alone: 50 / 38 / 39 ms (FEc, at another
time). The same configuration took between 175 and 590 ms per frame in other runs of this work, depending on the
load, so only the figures of a pair compare. In a 300-frame profile (`PROF=1`, with `PHRELIN=1`) the front end took
13 ms per frame (tracking 11, new points 1.6, images 0.2: they are decoded in the background), the realignment 9 ms
plus its second solve; with `PHRELIN=1` the full runs (FEa, at another time) took 235 / 255 / 276 ms per frame.

## Points seen again (step 6)

The XGA1 logs contain observations of landmarks seen again (R_01: 117 938 of 1 232 537, R_03: 76 493, R_02: 1 215).
Reading a log, the estimator keeps a point through a gap of up to `GAPMAX` frames only if the log says it returns
(`lastFr` is filled from the whole log before the first frame). With `GAPMAX=30` the same logs give ATE 0.073 m on
R_01 and 0.065 m on R_03, against 0.065 and 0.056 m of the own front end, which sees no point again; the error per
5 s does not change (0.52 and 0.51 %). So the higher ATE of the own front end on R_01 and R_03 is this, and a front
end running with the estimator cannot know which lost points will return.

`REACQ` keeps every point that the tracker loses while it has rows in the estimator (about 13 per frame on R_01)
for `GAPMAX` frames, at most `REMAX` of them, and looks for them again: 1 = as `mapQuery` (candidates seen from a
similar direction and distance, zncc on a grid of 2 px within 24 px, a common offset per camera by vote, alignment
at that offset), 2 = the plain alignment from the predicted place. A point found again is an ordinary observation
of the kept point and is tracked on. R_01; the first four rows were run with `PHRELIN=1`, the others with
`PHRELIN=0` ("kept" is the cap `REMAX`; the last column counts the observations of the frame in which a point is
found again, after gating, not those of its later tracking):

| R_01_easy | `PHRELIN` | error per 5 s | ATE | kept, at most | observations of points found again |
|---|---|---|---|---|---|
| no re-acquisition (FEa) | 1 | 0.52 % | 0.065 m | 0 | 0 |
| `REACQ=1` (FEr) | 1 | 0.57 % | 0.070 m | 3000 | 4 561 |
| `REACQ=1 REMAX=600` (FEr2) | 1 | 0.52 % | 0.071 m | 600 | 2 131 |
| `REACQ=2 REMAX=600` (FEr3) | 1 | 0.55 % | 0.065 m | 600 | 5 141 |
| no re-acquisition (FEb) | 0 | 0.50 % | 0.065 m | 0 | 0 |
| `REACQ=1 REKNOWN=1` (FEr4) | 0 | 0.58 % | 0.059 m | 3000 | 3 980 |
| `REACQ=3 REKNOWN=1` (FEr5) | 0 | 0.59 % | 0.052 m | 3000 | 7 476 |
| `REACQ=3 REKNOWN=1 REAGE2=20` (FEr6) | 0 | 0.60 % | 0.056 m | 3000 | 5 066 |
| kept, never looked for: `REACQ=1 REN=0 REKNOWN=1` (FEr7) | 0 | 0.53 % | 0.106 m | 3000 | 0 |
| kept, never looked for: `REACQ=1 REN=0` (FEr8) | 0 | 0.54 % | 0.097 m | 3000 | 0 |
| XGA1 (FEx) | | 0.52 % | 0.044 m | | 117 938 in the log |

`REACQ=3 REKNOWN=1` on the other two: R_02 1.36 % (0.590 m) against 1.26 % (0.510 m) without, R_03 0.63 % (0.055 m)
against 0.53 % (0.056 m). `REAGE2=20` on R_03: 0.63 % (0.055 m).

What the runs show:

- Keeping 3000 points that are never observed again costs ATE by itself (0.065 to about 0.10 m on R_01), with the
  error per 5 s nearly unchanged.
- Looking for them brings the ATE back down, below the run without kept points when `REKNOWN=1` (0.052 to 0.059 m
  on R_01), but the error per 5 s is then higher on all three recordings (0.50 to 0.59, 1.26 to 1.36, 0.53 to
  0.63 %). It is not a net gain, so `REACQ` is off by default.
- With 3000 kept points an eliminated keyframe scalar is coupled to about 2750 points instead of 560, and the
  estimator's own statistic "retained fraction weighted by the coupling" falls from 0.96 to 0.78 (`POL=0` gives every
  coupled point an equal share of the scalar's row). `REKNOWN=1` gives the kept points no share (for them the scalar
  is taken as known, as `POL=2` does for every point). The statistic counts such a point as fully retained, so its
  value with `REKNOWN=1` (0.90 to 0.91) is not comparable with the two above.
- `REKNOWN=1` does not help the kept-and-never-searched run (0.106 against 0.097 m), so the shares are not what
  costs the ATE there. With the search on, the two runs that differ in `REKNOWN` also differ in `PHRELIN` (FEr and
  FEr4: 0.070 and 0.059 m), so its effect there is not isolated.

Not tested: why the kept points cost ATE. One candidate is the selection of the latents, which keeps the 30
directions that couple most to all the points that have rows, kept ones included; no run was made to check it.

## Known problems

- Points seen again: see above. Not solved; the ATE on R_01 and R_03 stays above the reference.
- Every result is a single run; no repeated or perturbed runs were made, so how much of a difference between two
  rows is chance is not known. FEa and FEb, which differ only in the realignment, differ by at most 0.02 % and
  0.011 m.
- The estimator gates more of the front end's observations than of the logs, which `fast.cpp` had already gated:
  7.2 / 9.2 / 15.0 % of the observations given on R_01 / R_02 / R_03, against 4.0 / 5.0 / 6.8 % with XGA1. On R_01,
  36 % of the corner observations belong to tracks dropped after three gates, with or without the front end.
- A frame without an image gets no photometric observations (the points wait); none of the three recordings has
  one, so this path has not run.
- `PHOTO=2` (no corner tracks) and one host camera (`PHCAMS=1`) compile and were not run.
- The intrinsics used by the front end are the factory ones; the camera rotations and positions are the estimator's
  current ones.
- The job files `out/jobs/fe_3.txt` and `fe_5.txt` to `fe_7.txt` name a development binary `build/brk_fe2` that
  has been removed. `build/brk_fe` is the same code; to repeat the lines of `fe_3.txt` with it add `PHRELIN=1`
  (the default at the time), and new tags.
- A script that waited for one queue to end and then started the next was refused by the permission system. It was
  not run and has been removed; the queues were started one by one instead.
