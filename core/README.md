# srif: the bracket estimator in Rust (`srif/core`, package and binary `srif`)

A visual-inertial estimator: a square-root information filter over a sliding window of frames, with the points
eliminated per solve (Schur complement), keyframes and latent directions in a dense block, and a photometric front end
next to the corner tracks. It reads the tracks file of `srif/track` (inertial samples and corner tracks per frame) and,
for the front end, the images (PNG folders, or the Aria `.vrs` recording); it writes one pose line per frame.

Since 2026-11-27 this crate is the consolidation of the estimator and its experiment copies
(`docs/reports/CONSOLIDATION.md`; the copies are in git under the tag `srif-copies-2026-11-27`). Its verification
against the binaries it replaces: `docs/reports/one_crate.md`. Design overview: `srif/docs/DESIGN.md`; building,
running and evaluating: `srif/README.md`. "The estimator directory" below is
`experiments/msckf_curvature_cpp/causal/sliding_marg/real` of the repository this folder comes from (the frozen
binaries `build/srif_u*`, the C++ code `brk.cpp`); it is not part of `srif/`.

## The default

**The default is what `srif/run.sh <tag> <seq>` runs with this binary and no further switch**: run.sh's reference
configuration (sensor noise, 1 keyframe + 30 latents, host-relative points with first-estimate Jacobians, the start
alignment `VIA=10 VIAT=5 VIAFIT=5` with start rule `VIARULE=2`, the photometric front end `PHOTO=1`) plus, on a LaMAria
recording, the Aria profile `srif/profiles/aria.env` (calibration states with their safe start, the parasitic-light
row time where the recording has exposures, the Earth's vertical rate, historical keyrigs). On TUM-VI no profile is
added. Frozen binaries in `build/` of the estimator directory: `srif_u7` is this crate as consolidated (2026-11-27);
`srif_u8` adds the cross-blurred alignment without the row-time model and the rig fallback of `aria_rgb.rig` (step
B2 of `docs/reports/one_crate.md`). With that configuration, and with every switch below off, both compute what `srif_u6`
(the default before the consolidation) computes, bit for bit (trajectory, observation log, log lines). Everything described below as a switch is off unless
it says otherwise.

## Build, test, run

    TARGET=vrs srif/build.sh build --release -p srif -p srif-track -p srif-vrs -p srif-eval --features srif/vrs,srif-track/vrs
                                                  # the default binaries of the run scripts: target/vrs/release/srif,
                                                  # srif-track, srif-vrs, srif-eval (srif/run.sh, tracks.sh, get_lamaria.sh)
    TARGET=vrs srif/build.sh test --release -p srif --features vrs --lib          # unit tests
    TARGET=m32 srif/build.sh build --release -p srif --features f32,vrs           # single precision
    CUDA_HOME=/usr/local/cuda-13.5 TARGET=mcuda srif/build.sh build --release -p srif --features cuda,vrs   # + GPU
    srif/regress.sh [quick|full]                                                  # the regression suite
    srif/run.sh <tag> <seq> [PROFILE=aria_rgb] [BIN=<binary>] [ENV=val ...]       # one recording

`srif/build.sh` runs cargo inside the memory guard (`srif/tools/memguard.sh`). Feature `vrs`:
images from the `.vrs` recording (`PHVRS=<file>`, set by run.sh when the PNG folders are empty or `VRS=1`; Meta's VRS
library, `srif/vrs/README.md`); `f32`: the computation in single precision; `cuda`: the GPU paths (`GPU=1`; kernels and
documentation in `srif/gpu`).

Command line (the run scripts call `real`):

    srif real <tracks.txt> <observation log | -> <out.txt>   # a recording; an observation log replaces the front end
    srif sim <seed> <T> <N> <L> [near|mid|far]                # simulation
    srif spin <seed> <frames> <points>                        # simulation of turns in place (historical keyrigs)
    srif dump <tracks.txt> <observations> <out tracks.txt>
    srif selftest
    srif smooth <records> <causal trajectory> <out> [<cal>]  # backward smoothing of a run made with RTS=<records>
    srif bridge <tracks.txt> <trajectory> <out>               # the gaps of a run of several segments bridged (srif/bridge.sh)
    srif bajump <trajectory> [<segment file>]                 # the rule BAJUMP applied to a trajectory file

Threads: `OMP_NUM_THREADS` (the rayon pool). Results do not depend on the number of threads (fixed chunks, fixed
summation order). The run's log (stderr) ends with the counters, the calibration states with their sigmas, and "time
per frame (ms)"; `PROF=1` adds the time of every stage, `FRAMETIMES=<file>` one line per frame.

Profiles (`srif/profiles/`, applied by `srif/run_profile.sh`, which run.sh calls on a LaMAria recording):

| profile | what it adds to run.sh |
|---|---|
| `aria` | (default on LaMAria) calibration states `CAL=r0t0r1t1i0i1gm` with their safe start, the parasitic-light row time (`PLS=1 ...`, only where `cam0/expo.csv` and `cam1/expo.csv` exist), the Earth's vertical rate (`EARTHLAT` from `aria_latitude.txt`), historical keyrigs `HIST=1 HISTGATE=20`, the start's safety net `VIASN=10`, the tracking-lost rule `TRKPTS=10`, the accelerometer-bias jump rule `BAJUMP=0.12` |
| `aria_rgb` | `aria` plus the RGB camera in its recommended setting: `RGB=1 RGBUSE=3 RGBTRY=100 RGBTEMAX=10`, `CAL` + `r2t2i2`, time offset `RGBTD=-2.5` ms and readout `RGBRO=5` ms fixed, the stream's 10 Hz, side data from the `.vrs` (`VRS=1`) |
| `tumvi` | nothing |
| `aria_v1` | the profile before 2026-11-26 (with `VIARULE=1` and `build/srif_u5`: the default of that time) |

## Switches

Environment variables, read once at the start (`config.rs` and the setup function of each part). The table holds the
switches of the features of this README; the many tuning switches of the solver and the front end keep the names
and defaults of the C++ estimator (`brk.cpp`, `BRACKET.md`) and are listed in `config.rs` and `photo/mod.rs`
(`Opts`). "Default" is the binary's value when the variable is not set; run.sh and the profiles set some of them (the
default above).

| switch | default | what it does |
|---|---|---|
| **start** | | |
| `VIA=k` | 0 | align the first k + 1 frames (velocity and tilt from the corner tracks and the inertial samples) before the first solve; run.sh: 10 |
| `VIAT=s`, `VIAFIT`, `VIASTEP`, `VIAMAX`, `VIABASE` | 0, 6, 5, 19, 10 | grace time: refused alignments start again from a later first frame within s seconds (run.sh: `VIAT=5 VIAFIT=5`); fit threshold (sigma); frames between attempts; last attempt; frames to the next first frame |
| `VIARULE` | 0 | 1: start at rest only with little parallax and a second sign of standing; 2: also a speed bound `VIAVMAX` (3 m/s) and the plausible candidates kept for the end of the grace time (run.sh: 2) |
| `VIASN=s`, `VIASNV`, `VIASNK` | 0, 4, 0 | safety net: a speed above `VIASNV` m/s within s seconds of the filter's start restarts the run from that frame and drops what the segment wrote; repeated until a start holds (`VIASNK` > 0: at most that many times per segment); the Aria profile sets `VIASN=10` |
| `STARTWARN=s` | 10 | a three-line `WARNING:` banner on stderr when the start that holds gives a first pose more than s seconds after the run's first frame (0: off); also writes the segment file |
| `DIVV=v`, `DIVOK`, `DIVBACK`, `DIVHOLD`, `DIVK` | 0, v/2, 5, 60, 50 | restart after a divergence: a speed above v m/s (or a non-finite state) after the `VIASN` window ends the segment at its last healthy frame (last frame at most `DIVOK` m/s, `DIVBACK` s earlier, at most `DIVHOLD` s back), removes the poses after it, restarts from that frame and splices the new segment on (at most `DIVK` times); segment file `<trajectory>.seg` |
| `TRKLOST=share`, `TRKMIN`, `TRKWIN`, `TRKSTART`, `TRKSN`, `TRKBACK` | 0, 20, 5, 5, 15, 1 | tracking lost (no speed test): the median over the last `TRKWIN` s of the share of corner tracks the newest-frame gate rejects (all observations when fewer than `TRKMIN` corner tracks are judged; 1 when fewer than `TRKMIN` observations are) above `share`, after the first `TRKSTART` s of a start; within `TRKSN` s of the start the start is discarded as by `VIASN`, later the segment ends `TRKBACK` s before the window and the run restarts as after `DIVV` (`DIVK` shared); needs `GATEMODE=1` |
| `TRKPTS=N`, `TRKPTSWIN`, `TRKPTSOK`, `TRKPTSLOOK` | 0, 3, 3N, 10 | tracking lost, second criterion: fewer than N well-tracked points at a finite distance (the health log's n_fin: kept in the newest frame, at least `HLAGE` frames old, inverse distance at least `HLRHO`) at every solved frame of the last `TRKPTSWIN` s; otherwise as `TRKLOST` (`TRKSTART`, `TRKSN`, `VIASNK`, `DIVK`), except that after a loss mid-run h is `TRKBACK` s before the start of the low stretch (looked back for from the window's first frame while n_fin < `TRKPTSOK`, at most `TRKPTSLOOK` s; 0: from the window); on alone or with `TRKLOST`, tested after it; the Aria profile sets `TRKPTS=10` |
| `BAJUMP=d`, `BAJLO`, `BAJWIN`, `BAJLAG`, `BAJSTART`, `BAJLOOK`, `BAJBACK` | 0, 0.05, 12, 2, 60, 10, 1 | a jump of the accelerometer bias (no speed or point-count test): d, the distance of a trajectory line's accelerometer bias from the per-axis median of the segment's lines from `BAJWIN` to `BAJLAG` s before it, above d m/s^2 at a line later than `BAJSTART` s after the filter's start ends the segment `BAJBACK` s before L, the last line with d < `BAJLO` within `BAJLOOK` s before the alarm, and the run restarts as after a loss of tracking mid-run (`DIVK` shared); tested after the other rules; the Aria profile sets `BAJUMP=0.12`; `srif bajump` applies it to a trajectory file |
| `RESTPH=1`, `RESTW`, `RESTA`, `RESTMAX` | 0, 0.25, 0.5, 10 | after a start at rest, the photometric front end makes and follows no point until the inertial samples of a frame show motion: rate above `RESTW` rad/s or accelerometer sd above `RESTA` m/s2, or `RESTMAX` s have passed |
| `START=n`, `PHSTART=s`, `INITIT`, `INITITS`, `INITGATE` | 0 | first frame of the run; front end only after s seconds; fewer iterations and another gate during the first seconds |
| **calibration states** | | |
| `CAL=<tokens>` | (run.sh: `r0t0r1t1`) | states: `r<k> t<k>` camera k's rotation / position, `i<k>` its intrinsics (`CALINT`), `gm` `am` the gyroscope / accelerometer matrices, `td` `ta` time offsets of the samples, `oc<k> ro<k>` camera k's time offset / readout (`tc ro`: camera 2); `PREINT` adds `gs g2 ao gn an` |
| `CALINT`, `CALINP`, `CALGSC`, `CALNO`, ... | all, 1 px, 1e-3, 3.49e-3 | which intrinsics; priors and walks of every block (VI-BA's, `srif-models::priors`) |
| `CALHOLD=s`, `CALHOLDBG`, `CALOPEN=s`, `CALFCPL`, `CALMEAN=<file>`, `CALRESET` | 0 | the safe start: states held at the factory values for at least s seconds and until the gyro bias settles, then opened over s seconds; the two focal lengths coupled; a thermal mean; a reset of the states |
| `STATELOG=<file>`, `CALCOVN`, `CHK=1`, `RESCORR=1` | - | per-frame state log; how often the sigmas are computed (100); derivative checks; residual correlation diagnostic |
| `CONS=<tokens>` | - | consider states: these tokens of `CAL` (same syntax; a token that is not a state of the run is an error) are used with their uncertainty but not updated, the Schmidt filter (section "Consider states"); not with `LIFT` or `GPU=1` |
| `CONSBETA=b` | 0 | in [0, 1): the share of the update the considered states receive (the partial update; 0: Schmidt) |
| `CONSLOG=n` | 0 | every n-th frame a line per considered column: sd before the slide, what the slide would have left, what is kept, the value |
| **inertial model** | | |
| `EARTHLAT=<deg>`, `EARTHNORTH`, `EARTHCOR`, ... | - | the Earth's rotation in the gyroscope model (vertical component from the latitude; horizontal with north; Coriolis) |
| `PREINT=1`, `PRESEG=zoh`, `PRETD`, `IMURAW` | 0 | the RC pre-integrator as the inertial factor; zero-order-hold segments; a time shift of the samples; raw samples (needed by `td ta` and `PRESEG`) |
| **cameras and observation time** | | |
| `RIG=<name or file>`, `RIGDIR=<dir>` | none | a rig file (`rigs/aria.rig`, `aria_rgb.rig`, `tumvi.rig`, `sim_c4.rig`, built into the binary; with `RIGDIR` read from `<dir>/<name>.rig`; or a path): `KEY=value` lines put into the environment unless already set. Without it the rig is built from the switches below and computes the same numbers |
| `RIG_NCAM`, `CAM<k>_*` | 2 (3 with `RGB=1`) | per camera k: `CAL STREAM RECORDS LEAD STEP TEMAX SHUTTER READOUT OFFSET TIME TMODEL PLS EXPO WIN STATES ROTSIG TRSIG OFFSIG OFFRW ROSIG RORW CHART FE DIAG` and, for an auxiliary camera of the front end, `USE N LEV W DEC HOST TRY MAXR THMAX ANCHOR PARTNER` (section "The rig") |
| `PLS=1`, `PLSEPS`, `PLST0`, `PLSINT`, `PLSSMEAR`, ... | 0 | the parasitic-light row time of the Aria SLAM cameras: each observation taken at the time its row's ghost image makes it (needs `$PHDIR/cam<k>/expo.csv`) |
| `PLSALL=1` | 0 | the parasitic-light evaluation for every camera, as the RGB copy `core_rgb` did (in git under the tag srif-copies-2026-11-27; only for comparisons with its binaries, `out/jobs/rg_bin`) |
| **RGB camera** | | |
| `RGB=1` | 0 | the Aria RGB camera as camera 2: rolling shutter, its own stamps, observations at the moved pose; images from `PHVRS` |
| `RGBCAL=<file>`, `RGBCSV=<file>` | from `PHVRS` | its calibration (lines K E S T) and the records of its stream; when not given they are made from the `.vrs` (`srif_vrs::rgb`) |
| `RGBTD`, `RGBRO` | T line (0), 5 | time offset and readout (ms; the profile: -2.5, 5) |
| `RGBTEMAX=<ms>` | 0 (no bound) | images exposed longer are not used; when every image is too long (night) the camera stays configured without observations |
| `RGBUSE`, `RGBTRY`, `RGBN`, `RGBLEV`, `RGBW`, `RGBHOST`, `RGBSTEP`, `RGBLEAD`, `RGBMODEL`, `RGBJV`, `RGBCHART` | 3, 0, `PHN`, 1, 1, 0, 1, 5, 2, 1, 1 | front end use (1 follow points into it, 2 make points on it), candidates per frame, points wanted, image level, weight, host, every k-th image, lead (ms), time model, velocity columns, chart |
| `RGBDIAG=1` | 0 | one log line: the RGB residuals of the newest frames by motion blur (no effect on the estimate) |
| **front end** | | |
| `PHOTO` | 0 | 1: photometric points next to the corner tracks (run.sh: 1); 2: instead of them |
| `OBSLOG=<file>` | - | the observation log (every observation of every frame; replayable); across a restart that keeps a segment it goes on, the lines of the frames after the segment's last kept frame cut off (section "Restart after a divergence") |
| `PHCANDCORN=1` | 0 | the new-point candidate of a cell: among its pixels above the gradient threshold, the one of largest corner response (smaller eigenvalue of the structure tensor over the template's window, `PHR`) instead of the strongest gradient; refused with the GPU front end |
| `SEMMASK=<file>` | - (off) | semantic label maps (a low-resolution map of class ids per frame and camera, written by a separate tool; format in `photo/sem.rs` and section "Photometric front end"): at a frame within 5 ms of a record of camera c, every point observed by c in a cell of a killed class is dropped, with or without rows (its observations leave all frames of the window, it is never observed again, the front end forgets its track, a point kept for re-acquisition or held by a keyrig is removed), before the frame's solve; the new-point candidates of that frame and camera in killed cells are refused. One line at the start, one at the end (`SEMMASK: records read ..., frames matched ..., points dropped with rows / without rows by class, candidates refused`). An unreadable file or bad header stops the run. Needs `PHOTO` and `PHCAL`; refused with the GPU front end |
| `SEMKILL=<list>` | 1,2,3 | (`SEMMASK`) the killed class ids, comma-separated: 0 other, 1 sky, 2 person, 3 animal, 4 vehicle, 5 vegetation, 6 water (an unknown id in the file counts as 0). Without `SEMMASK` this and the other switches of the rule (`SEMSKYRHO`, `SEMSKYAGE`, `SEMSKYIN`, `SEMDELAY`, `SEMSTART`) have no effect, and one start line says the rule is inactive (the Aria profile sets them; the label maps come from `SRIF_SEM`, see the top-level README) |
| `SEMSHORT=<list>` | - (off) | (`SEMMASK`; without it the run stops) class ids on which only short tracks are allowed: a point labelled at a map frame (an observation in such a cell) is cut when its track spans `SEMSHORTAGE` frames (its observations so far stay and are used; its identifier is never observed again, it is never made dormant or kept), and a successor (new identifier) is started at its pixel in the cut frame. These classes are not killed even when listed in `SEMKILL`, and their candidates are not refused. One line at the start, one at the end. Section "Short tracks on semantic classes" |
| `SEMSHORTAGE=n` | 10 | (`SEMSHORT`) frames a labelled track may span, counted from the frame of its first observation by the front end (probation included) to the cut frame inclusive; at least 2 |
| `SEMSHORTLOG=<file>` | - | (`SEMSHORT`, diagnostic) one line per label, cut and successor (format in `photo/sem.rs`) |
| `SEMSKYRHO=<rho>` | - (off) | (`SEMMASK`, class 1 in `SEMKILL`; no effect without `SEMMASK`; the run stops with `SEMSHORT` on class 1) far sky points only: a point observed in a sky cell (and in no cell of another killed class) is dropped only if the estimator has it, its age is at least `SEMSKYAGE` frames and \|its inverse distance `Pt::f[2]`\| <= rho (1/m; inverse depth along the optical axis of the camera its chart is anchored to); otherwise it is kept as an ordinary point. Sky candidates are not refused. The start line names the rule, the end adds a `SEMMASK: (SEMSKYRHO ...)` line: sky points judged, dropped as far, kept as near, too young, unknown to the estimator |
| `SEMSKYAGE=n` | 20 | (`SEMSKYRHO`) smallest age (frame minus the frame of the first observation: by the front end for its points, probation included; by the estimator for a corner track) of a sky point dropped |
| `SEMSKYIN=<px>` | - (off) | (`SEMSKYRHO`; the run stops without it) the inside of the sky dropped outright: a sky cell is inside when every cell whose rectangle lies within px raw pixels of its own (distance between the rectangles, 0 for touching cells) is sky too; cells outside the grid and cells of the image's dark rim (centre more than 300 px from the middle of the grid) do not count as another class. A point observed at a map frame in an inside sky cell is dropped (counted apart), candidates there are refused; the other sky cells (the edge) are judged as `SEMSKYRHO` has it. The start line gives the share of sky cells that are inside, the end adds a `SEMMASK: (SEMSKYIN ...)` line: inside cells, points dropped as inside sky (with rows, without), the edge's judged / far / near / young / unknown, candidates refused in inside cells |
| `SEMDELAY=n` | 0 (off) | (`SEMMASK`; not with `SEMSHORT`) delayed label maps, as from a labelling network beside the estimator that needs n frames per image: the record of the k-th camera (k = 0, 1 in file order) of a map frame F is applied at frame F + (k + 1) n. At F the raw pixels of the observations it would judge are kept (all point kinds but matcher points, the points made in F included); when it is applied, those of points still alive are judged with the points' state and age of that frame and the points to drop are dropped then. No candidate is refused. The end adds a `SEMMASK: (SEMDELAY ...)` line: records applied and left unapplied at the end, observations kept, points dropped (of them made at the map frame), kept points already dead or gone |
| `SEMSTART=n` | - (off) | (`SEMMASK` or `SEMLIVE`) no action while the filter starts: a map frame F is acted on only when the filter has started at a frame S before F (S: its first solved frame, the frame of the alignment with `VIA`, else the first frame; the hook of S runs before its alignment) and F >= S + n (n = 0 and n = 1 are the same rule). Every other map frame is skipped: nothing dropped or judged, no candidate refused, no `SEMSHORT` label, no `SEMLOG` line, and with `SEMDELAY` or `SEMLIVE` nothing kept, so its records are never applied; live, it is not submitted (the same decision as from a file, so the deterministic equality with `SEMMASK` and `SEMDELAY` holds). The end adds a `SEMMASK: (SEMSTART ...)` line: the frame S, map frames skipped and their records |
| `SEMLIVE=<command>` | - (off) | live label maps from a label-map server started as `sh -c <command>` (e.g. `tools/sem_server.py`): one child process, one worker thread; at every `SEMEVERY`-th frame the raw 8-bit images of cameras 0 and 1 are sent to it and its records are applied as a file's would be (all the switches of the rule act on them): with `SEMDELAY=n` exactly at F + (k + 1) n, waiting for a late record (deterministic, the output of `SEMMASK` with the same maps and `SEMDELAY`), without it as soon as they arrive (a map frame is skipped while the previous one is computed; not reproducible run to run). Not with `SEMMASK` or `SEMSHORT`; needs `PHOTO` and `PHCAL`, refused with the GPU front end. A child that ends before its header line or writes a bad one stops the run; one that stops serving mid-run gives one message and the rule stops acting. One line at the start, one at the end (`SEMLIVE: ...`). Section "Live label maps" |
| `SEMEVERY=n` | 20 | (`SEMLIVE`; without it the run stops) the map frames: frame index a multiple of n |
| `SEMSAVE=<file>` | - | (`SEMLIVE`; without it the run stops) every record received is also written to a file of the `SEMMASK` format, in arrival order (= time order), for later runs with `SEMMASK` |
| `SEMLOG=<file>` | - | (`SEMMASK`, diagnostic, no effect on the estimate) at every map frame before any drop, one text line per observation of camera 0 or 1 of a point not dead, all classes: `fid id cam x y class known rho rows age kind stereo parallax_deg baseline_m fate` (raw pixel; class -1 without a record; rho, rows 0 when unknown; kind 0 photometric, 1 corner track, 2 matcher; stereo -1 when not a front-end point; parallax and perpendicular baseline to the host view of a photometric point whose template was never renewed, else NaN; fate 0 kept, 1 dropped, 2 dropped as far sky, 3 dropped as inside sky; with `SEMDELAY` written when a record is applied, fid that frame, x y the map frame's pixel, parallax and baseline NaN, a 16th column the map frame; details in `photo/sem.rs`) |
| `PHXBLUR=1` / `=2` / `=3`, `PHXBK`, `PHXBMIN`, `PHXBM`, `PHXBN` | 0, 1, 0.75 px, 5 px, 9 | cross-blurred alignment at level 0: the template smeared with the target image's motion blur against the image smeared with the host's (1), or each side smeared only with what it lacks of the smallest common blur (2) or of the linear common blur (3, extras scaled by `PHXBK` in (0, 1]), when the two differ by more than `PHXBMIN`; margin of the stored patch; samples per blur segment |
| `PHRENEW=1`, `PHRENEWZ`, `PHRENEWMIN` | 0, 0.9, 5 | renewing a point's template after the solve from a frame where it was aligned in its template's camera with at least this correlation, the template at least this many frames old (section "Photometric front end") |
| `PHRENEWSM`, `PHRENEWAGE`, `PHRENEWWARP`, `PHRENEWLOG` | 1.0 px, 0, 0, 0 | (with `PHRENEW=1`) reasons: (a) the smear at the point shorter than the template frame's by this much (0: off); (b) the template at least this many frames old (0: off), (c) a singular value of the warp from the template's view outside [1/x, x] (0: off), both only when the smear is not longer; every n frames a line with the renewals |
| `PHW2=1`, `PHW2SIG`, `PHW2MIN` | 0, `PHSIG`, `SIGPX` | every observation made by a patch alignment (live points in both cameras, the stereo partner at creation, cross-camera following, points found again, realignment) gets a 2x2 weight on top of `PHW`: residual w M (project - z) with M = A F A^-1, F the patch's square-root information relative to the floor `PHW2MIN` px (intensity sigma `PHW2SIG`; eigenvalues min(1, floor / sigma) in [0, 1]: 1 in a well-conditioned direction, about 0 along an edge), A = dz / dpixel; gate and Huber act on the weighted residual (`PHW2GATE=1`: the gates on the residual without the matrix). The observation where a template is cut, corner tracks and matcher observations keep the scalar. Two log lines `PHW2: ...` at the end. Refused with `GPU=1`, with `PHOTO=0` and with a replayed observation file |
| `PHRETRY=<n>`, `PHRETRYD`, `PHRETRYW` | 0 (off), 2.5 px, `PHW` | a point the front end has just lost, with rows in the estimator, is tried again in each of the next n frames by the plain alignment from its predicted place (host camera, then the other one) with the limits of a tracked point, accepted only within `PHRETRYD` px of the prediction; independent of the keyrig conditions of `HIST`, no consensus test, the estimator's gate and strikes as for any observation; weight `PHRETRYW` (and the `PHW2` direction weight). The estimator keeps the point through the window; a point not found is afterwards as without the switch (`HIST`/`GAPMAX` decide; without `REACQ` dropped). Works without `REACQ`/`HIST`. One log line `photo: PHRETRY=...` at the end. Refused with the GPU front end |
| `LPALOG=<file>`, `LPALOGN` | -, 5 | alignment log: 20 f32 per photometric alignment of every n-th frame (no effect on the estimate) |
| `PHW2GATE=1` | 0 | (with `PHW2=1`, refused without it) the gates (newest-frame gate, also during the `INITGATE` seconds, and the gate of the linearization `ingest_ob`) judge an observation that carries a direction weight by its residual without the matrix, w (project - z), as with `PHW2=0`; rows, Huber weight and solve keep w M (project - z). One more `PHW2: ...` line at the end: observations with a matrix judged by the newest-frame gate, gated, of those passed by the weighted residual, and the reverse. Refused with `GPU=1` |
| `GATE2=x`, `GATE2AGE=n` | 0 (off), 20 | an observation of a point of age n frames or more (its frame id minus `Pt::born`, the frame in which the estimator created the point) is gated at x instead of `GATE`: newest-frame gate (not during the `INITGATE` seconds), the gate of `GATEMODE=0`, the gate of the linearization. One line at the start, one at the end (`GATE2: ...`: observations judged by x and gated, per gate). Refused with `GPU=1` |
| `SIG2=f`, `SIG2AGE=n` | 0 (off), 20 | an observation of a photometric point (not a corner track of the tracks file, not a matcher point) of age n frames or more when it is made has its weight `Ob::w` divided by f (sigma times f) when it joins its frame, so that gate, Huber, rows and solve all see it; the observation that creates the point and those of younger points are unchanged; with `PHW2` the matrix stays. A point found again by a historical keyrig or by `PHRETRY` keeps its age. One line at the start, one at the end (observations given the factor). Refused with `GPU=1` |
| `STRIKEYOUNG=n` | 0 (off) | (`GATEMODE=1`, refused otherwise) a point whose age (as `GATE2`) is below n frames when the newest-frame gate gives it a strike is dropped at that strike (`Brk::dead`), whatever `STRIKES` is; older points follow `STRIKES`. One line at the start, one at the end (points dropped at a strike that `STRIKES` would have kept) |
| `STRIKEHEAL=k` | 0 (off) | (`GATEMODE=1`, refused otherwise) a point with strikes that the newest-frame gate judged and kept in k consecutive frames in which it judged it has its strike count set back to 0; frames in which the point is not judged (on probation, keyrig points not judged) neither count nor break the run, a strike starts it again. One line at the start, one at the end (strike counts set back to 0) |
| `SIGSTRIKE=f` | 0 (off) | (`GATEMODE=1`, refused otherwise) an observation of a photometric point (as `SIG2`) whose point has at least one strike when the observation joins its frame has its weight `Ob::w` divided by f; with `SIG2` both factors apply; a point whose count `STRIKEHEAL` set back to 0 is no longer scaled. One line at the start, one at the end (observations given the factor). Refused with `GPU=1` |
| `GATELOG=<file>` | - | log of the newest-frame gate: 12 f32 per observation it judges (record below; no effect on the estimate) |
| `HEALTHLOG=<file>`, `HLAGE`, `HLRHO` | -, 10, 0.01 | health log: one text line per solved frame, the newest frame's correction against its inertial prediction, its speed, its gate statistics and the geometry of its points of age at least `HLAGE` frames (finite: inverse distance at least `HLRHO` 1/m) (columns below; no effect on the estimate) |
| `REACQ`, `PHRELIN`, `PHN`, `PHCAMS`, ... | (C++ defaults) | search for lost points, realignment, points wanted, cameras (`photo/mod.rs` `Opts`) |
| **keyframes** | | |
| `KFSHARP=<s>`, `KFSHARPPX` | 0, 1.5 px | a frame is also made a keyframe when at least s seconds have passed since the last keyframe and its predicted smear is at most `KFSHARPPX` (section "The estimator"); needs the exposures as `PHXBLUR` does |
| `KFSHARPONLY=1`, `KFSHARPMAX` | 0, 3 s | (with `KFSHARP`) the ordinary rule (`KFTHR`, `KFGAP`) makes no keyframe at a frame whose predicted smear is above `KFSHARPPX` unless `KFSHARPMAX` seconds have passed since the last keyframe |
| `KFSHARPEXP=<ms>`, `KFSHARPLOG=<n>` | 0, 0 | the two rules only at frames exposed at least this long (0: always); every n-th frame a line `KFSHARPF` (frame, time, exposure, smear, keyframe, rule) |
| **historical keyrigs and matcher rigs** | | |
| `HIST=1`, `HISTN`, `HISTCELL`, `HISTRAD`, `HISTGATE`, ... | 0, 8, 45, 2, 0 | historical keyrigs: an eliminated keyframe keeps its pose as a dense variable and the points it hosted, which can be observed again (the profile: `HIST=1 HISTGATE=20`) |
| `HISTREHOST=1` | 0 (off) | (`HIST=1`, `HISTANCH=1`; refused with `MR=1`) the kept points of a keyframe that does not become a keyrig are not removed: they keep their own block, move to the newest keyframe with the other points (as with `REACQ=2` without `HIST`), and the front end looks for them as for the points of keyrigs, with the consensus taken per keyframe they were kept in (`HISTNMIN`, `HISTCONS`); no `HISTGATE` exemption. The anchoring of a keyframe's kept points (`hist_anchor_k`) is then done when it leaves, on copies, and kept only when it is adopted. One line at the start, one at the end |
| `HISTREAGE=<s>`, `HISTREMAX=<n>` | 10 s, 300 | (`HISTREHOST=1`) a waiting re-hosted point is removed after s seconds without an observation, when the keyframe it was kept in is farther than `HISTFAR` from the newest frame, when its rows fail the keep test (`HISTSIGB`, `HISTSIGR`) or its template is gone; at most n wait (the longest unseen go first) |
| `HISTID=1` | 0 (off) | (`HIST=1`; refused with the GPU front end) a dormant point of a keyrig that the plain alignment did not find in a frame is identified with a live photometric point of the same camera born after its loss (not a point of a keyrig or a re-hosted one): its own template and warp aligned from the live point's pixel must pass the usual tests and end near that pixel, in consecutive frames with a steady offset from the prediction; it then enters the consensus with the plain finds, and when accepted gets its observation as a found keyrig point while the live point is retired in the same frame (as a lost point that is not kept). The live point's earlier observations stay with it. One line at the start, one at the end; the front end's line every 200 frames adds the finds of keyrig points by frames since the loss (with `HIST=1`) and the counters |
| `HISTIDR`, `HISTIDK`, `HISTIDD`, `HISTIDN`, `HISTIDS`, `HISTIDLOG=<file>` | 20 px, 2, 1.5 px, 3, 2 px, - | (`HISTID=1`) live points within this distance of the prediction, nearest first; at most this many tried per point and frame; the alignment accepted within this distance of the live point's pixel; consecutive frames needed; largest change of the offset from the prediction over them; one line per pair that reached the persistence and kept its live point (frame, dormant point, live point, camera, frames since the loss, consecutive frames, correlation, offset x y, distance from the live point's pixel, outcome: 1 identified, 0 too few finds in the frame for a consensus, 2 off its median; finds in the consensus, its median offset x y) |
| `MR=1`, `MRSRC=file:<path>` | 0 | matcher rigs and matcher observations from a match file (needs `HIST=1`) |
| `MRN`, `MRRAD`, `MRGAPMIN`, `MRANG`, `MRHISTN` | 8, 5 m, 8 s, 60 deg, 1 | most matcher rigs; partner rigs: within, older than, viewing direction within, how many per query |
| `MRGATE`, `MRMINH`, `MRRATIO`, `MRMAXP` | 3 px, 50, 0.3, 150 | gates of the matches of a camera pair |
| `MRSIG`, `MRSTEREO`, `MRSTGATE`, `MRRHOSD`, `MRPHPTS`, `MRLOG` | 0.9 px, 1, 2 px, 1, 0, - | noise of a matcher observation; depth of a rig point from the rig's stereo match; prior of its inverse distance otherwise; the rig keeps its photometric points; log |
| `MRAUTO=<T>`, `MRAUTOTAU`, `MRAUTOHYS`, `MRAUTORIG` | 0, 5 s, 1.2, 1 | (with `MR=1`) matcher rigs active only while the smoothed mean age of the photometric points is below T frames (0: always active); smoothing time; off again above ratio x T; not active = deliveries suspended, query frames still rigs (1) or no query frames at all (0) |
| `TRKLOG=<n>` | 0 | every n frames a line `TRK` to stderr: frame, time, mean age of the photometric points per camera and over both, of the corner tracks, smoothed values, matcher rigs active (no effect on the estimate) |
| **lifted points** | | |
| `LIFT`, `FEJ`, `LROW`, `RELIN`, `GAUGE`, `ONECAM` | 0, 0, ... | lifted points and where their Jacobians are taken; gauge diagnostics; one camera only |
| **backward smoothing** | | |
| `RTS=<file>` | - | records for the backward smoothing: at every frame or keyrig that leaves, its conditional given what remains, from the solve's normal equations (section "Backward smoothing"); with restarts that keep a segment, the records of each ended segment k in `<file>.seg<k>`; the estimate is unchanged; not with `LIFT` or `GPU=1` |
| **bridging** (`srif bridge`, section "Bridging the gaps of a run") | | |
| `BRGCDELAY`, `BRGBBACK` | 15 s, 0 s | the far end c: this long after the next segment's first pose; the near end b: this long before the previous segment's last kept pose |
| `BRGDROP`, `BRGDROPLEN`, `BRGDROPLEAD` | auto, 120 s, 60 s | segments left out: `auto` (leading: a first segment shorter than `BRGDROPLEAD`, with the following ones shorter than it, up to the first segment of at least `BRGDROPLEAD`: the output then begins with that segment; the last segment is never left out; `BRGDROPLEAD=0`: no leading rule; inner: the segments after the first kept one and before the last that are shorter than `BRGDROPLEN`), `none`, or a list of indices `i,j` (one that names segment 0 leaves out the leading segments in the same way) |
| `BRGCAL`, `BRGCALTAB`, `BRGCALCOL` | interp, -, c | the inertial calibration states across a gap: `interp` (linear in time between b and c), `hold` (b's values), `off`; the calibration table of `srif smooth` they are read from (none: as `off`, with a warning); its causal (`c`) or smoothed (`s`) column |
| `BRGITER`, `BRGMAXIT`, `BRGTOL` | 20, 20, 1e-4 m | the iterate written (1: the single linearized pass); the most iterations; the largest position change that ends them (single precision: 1e-3 m) |
| `BRGSEG` | `<trajectory>.seg` | the segment file |
| `BRGBARO=<file>` | - | the barometer (lines `t_s pressure_Pa ...`, `srif-vrs dump-baro`): the height change from b to c tests every bridge and, with `BRGBAROUSE=1`, is one more condition of it (section "Bridging the gaps of a run"); unset: no barometer, the barometer's columns of the `.brg` hold `-` |
| `BRGBAROSD`, `BRGBAROWIN` | 1 m, 2 s | standard deviation of the barometric height change; half-width of the window whose median pressure gives the height at an end (at least 10 samples, else the bridge is solved without the barometer: `few`) |
| `BRGBAROUSE`, `BRGBAROFLAG` | 1, 5 | 1: the condition applied; 0: the test only; the flag gets the word `baro` when the innovation is at least this many standard deviations |
| `BRGCHI2` | 400 | a bridge is inconsistent when its nis exceeds this, or when the barometer's innovation is at least `BRGBAROFLAG` standard deviations; an inconsistent bridge is solved again by the tries of `BRGRETRY` (section "Bridging the gaps of a run"); 0: no test, no tries, the output as without retries |
| `BRGRETRY` | 3,6,9,12 | the tries of an inconsistent bridge, in order: `back` or `back:delay` (seconds added to `BRGBBACK` and to `BRGCDELAY`), comma-separated; `none` or empty: no tries |
| **computation** | | |
| `GPU=1`, `GPUSTAGES`, `GPURES`, `GPUMIX`, `PHPRE` | 0 | (feature `cuda`) the front end, solve and slide on the device |
| `SIMD=0`, `ROWCHUNKS=0`, `ELIMSEQ=1` | on | the scalar forms of the vector paths; one factorization of a stack of rows; sequential elimination (other rounding) |
| `NKHOLD`, `ELIMMAX`, `INITSTEP`, `GATEMIN` | 10, -, -, - | spread the work of the slide over the frames (run.sh: `NKHOLD=1 ELIMMAX=2 INITSTEP=1`) |

## The estimator

Port of `brk.cpp` (estimator directory) with the same model, command line, switches and output files; the work is
organized differently (results agree with the C++ to rounding). The window holds the newest frames raw; older frames
are eliminated into a dense block that keeps the keyframes, the calibration states, the latent directions (`LAT`) and
the historical keyrigs. A solve linearizes every active point once (`linearize.rs`: `layout` once per solve, `reduce`
per point, then three matrix products for all points); the slide adds the rows of leaving frames to the block
(`slide.rs`, `elim.rs`, `latents.rs`). Vector instructions (AVX2, FMA, found at run time) are used by the matrix
products, long dot products and the four-lane observation model (`obs4.rs`); `SIMD=0` gives the scalar forms.
Everything that runs in parallel is split into fixed chunks and summed in a fixed order.

**Keyframes at sharp frames** (`KFSHARP=<s>`; `kfsharp.rs`, called from the keyframe decision of `slide.rs`). The
predicted smear of a frame is the image motion over the exposure from the gyroscope rate less the bias, at the
principal point, the larger of the two SLAM cameras (`pls.rs` `smear_seg`, the data of `PLS` or loaded as for
`PHXBLUR`); the first frame at most `KFSHARPPX` after the gap becomes a keyframe too, and with `KFSHARPONLY=1` the ordinary
rule is held back at smeared frames (never the first keyframe or a matcher query frame). The end of the log has a line
`KFSHARP: frames judged ...` (keyframes by rule, suppressed, time between keyframes, share of sharp frames).

| module | what |
|---|---|
| `main.rs`, `config.rs`, `brk.rs`, `io.rs` | modes and the frame loop; the switches; the estimator's state; tracks file, observation log, trajectory lines |
| `points.rs`, `cam.rs`, `nav.rs` | observations, frames, points, the observation function; camera models; inertial prediction and transition |
| `linearize.rs`, `obs4.rs`, `optimize.rs`, `gatelog.rs`, `healthlog.rs` | the solve; four observations at a time; `add_frame` with the gate; the gate log (`GATELOG`); the health log (`HEALTHLOG`) |
| `slide.rs`, `elim.rs`, `latents.rs`, `kern.rs`, `qr.rs`, `mat.rs` | the slide, elimination of dense scalars, latents, dense kernels and factorizations |
| `cal.rs`, `calx.rs`, `cons.rs` | camera extrinsics; calibration states beyond them; consider states (`CONS`) |
| `start.rs`, `restart.rs` | start alignment, start rules, the start fix at rest; restarts (`VIASN`, `DIVV`, `TRKLOST`, `TRKPTS`, `BAJUMP`), the late-start warning, the trajectory across segments |
| `pls.rs`, `rs.rs`, `timing.rs`, `rig.rs` | parasitic-light row time; the motion table around a frame's stamp; the observation time of every camera; the rig |
| `hist.rs`, `histsim.rs`, `mr.rs` | historical keyrigs and their simulation; matcher rigs |
| `rts.rs`, `smooth.rs` | backward smoothing: the records (`RTS`); the backward pass (`srif smooth`) |
| `bridge.rs` | the gaps of a run of several segments bridged with the inertial model, the segments joined (`srif bridge`) |
| `pre/` | the RC pre-integrator (vendored, `pre/CHANGES.md`) and its factor |
| `lift.rs`, `gauge.rs` | lifted points; gauge diagnostics |
| `sim.rs`, `rng.rs`, `selftest.rs` | simulation; the C++'s random generator; selftest |
| `photo/` | the front end: `mod.rs` options and hooks, `track.rs` tracking and new points, `align.rs` alignment, `img.rs` images, `cand.rs` candidates, `lplog.rs` alignment log, `renew.rs` template renewal (`PHRENEW`), `fe_gpu.rs` its GPU path |
| `gpu.rs`, `gsolve.rs`, `gslide.rs`, `dstore.rs` | (feature `cuda`) the GPU switch, solve, slide and the rows resident on the device |

## Photometric front end (`photo/`)

Port of `brk_photo.inc` with the image primitives of `photo.hpp`. Points are made on a grid of candidates in the two
SLAM cameras (`PHCAMS=2`), their distance from a stereo search along the epipolar curve (`PHSTEREO`), followed by the
alignment of a 5 x 5 template from the predicted place, with a correlation test; lost points can be looked for again
(`REACQ`, and with `HIST` the points of the keyrigs). Same switches and observation log as the C++. Design:
`docs/reports/frontend.md`.

**Cross-blurred alignment** (`PHXBLUR=1`; `align.rs` `align_xblur`). At night the image of a point is smeared by the
motion during the exposure, differently in the host image (where the template was taken) and in the target image.
With the switch, when the two smear segments differ by more than `PHXBMIN`, the level-0 alignment compares the
template smeared with the target's kernel against the image smeared with the host's kernel, so both sides carry the
same blur. The kernels are the image motion of the frame's rotation over the exposure (`pls.rs` `smear_seg`: the
gyroscope rate at the stamp less the bias, the exposure of the image). They need only the exposures and the
gyroscope: with the parasitic-light model on (`PLS`) they come from its data; with it off, `PHXBLUR=1` loads the
exposures (`$PHDIR/cam<k>/expo.csv` or `CAM<k>_EXPO`) and the gyroscope rates for itself and nothing else of the model
acts. The start line `PHXBLUR: smear data ...` says which; without any exposure of cameras 0 and 1 (TUM-VI as run
today, or a LaMAria folder without `expo.csv`, where the profile drops the `PLS*` keys) the run stops at start with
a message. The end of the log counts the cross-blurred alignments (`PHXBLUR: cross-blurred alignments ...`).
(TUM-VI's exposures are in the dataset's `dso/cam<k>/times.txt`; converted to `t_ns,exposure_s` lines they could be
given as `CAM<k>_EXPO`: not done.) The template's patch with margin and the host's smear are kept when a point is made. Measured:
night +3.4 points of the official score on the two night training recordings, day +1.7 / +0.2
(`docs/reports/low_light_execution.md`); not the default.
`PHXBLUR=2` (`align.rs` `xblur_extra`) applies the smallest common blur instead of both: in target pixels a segment v
has the second moment v v^T / 12; with A from the host's segment (the template's blur) and B from the target's (the
image's), the least-trace matrix dominating both is D = A + (B - A)+ = B + (A - B)+ ((.)+: the positive part of the
symmetric 2x2 matrix, at most one positive eigenvalue). The template is smeared with the segment of (B - A)+ (mapped
to host pixels as in mode 1), the image with that of (A - B)+; parallel segments of 3 and 4 px give one extra of
sqrt(7) px on the shorter side, perpendicular ones mode 1's segments. The two sides agree in the second moments only
(a segment kernel is not Gaussian; mode 1 matches them exactly, convolution being commutative). Same trigger and
patch margin as mode 1; alignments whose two extras are both below 0.05 px are skipped (the plain alignment stays).
Everything else (data loaded, margin patch, `PHRENEW`, `KFSHARP`) is as with `PHXBLUR=1`. The end-of-run line adds
the skipped count and the mean lengths of the two extras against the host's and target's segments (mode 1's).
`PHXBLUR=3` (`align.rs` `xblur_linear`) takes the segments' lengths as adding (not their squares): with h the host's
segment and t the target's (t replaced by -t when t . h < 0), the common part is c = (s . b) b, b the unit bisector of
h and t, s the shorter of the two (c = 0 when either is shorter than 1e-6 px); the template is smeared with
k (t - c) and the image with k (h - c), k = `PHXBK` (1; in (0, 1], a smaller k adds less blur and leaves the two
sides apart). With k = 1 both sides reach the same end-to-end displacement h + t - c; parallel segments of 3 and 4 px
give one extra of 1 px on the shorter side, equal segments none, one segment zero mode 1's. Trigger, skip rule and
end-of-run line as in mode 2.

**Renewing templates** (`PHRENEW=1`; `photo/renew.rs`). Without it a point's template is taken once, from its first
image. With it, after the solve of a frame, the template of a point aligned in its template's camera (correlation at
least `PHRENEWZ`, the observation kept by the gate, not found again in this frame, at least `PHRENEWMIN` frames after
the template was taken) is taken again at the aligned pixel when the smear there is shorter than in the template's
frame by `PHRENEWSM` px, or (optional, not with a longer smear) the template is `PHRENEWAGE` frames old or its warp is
far from the identity (`PHRENEWWARP`). The template's view (pixel, rays, camera pose at the solved state and the pixel's
row time, smear, margin patch of `PHXBLUR`, frame `PPt::tf`) moves to that frame; the point of the estimator does not
change, and the frame of creation (`PPt::born`: the first frames' epipolar trace, ages, far cap, `LPALOG`) stays.
Only SLAM cameras; the smear needs the exposures as `PHXBLUR` does (the run stops without them); refused with the GPU
front end. The end of the log counts the renewals by reason and per point (`PHRENEW: templates renewed ...`).

**New points at a corner-response maximum** (`PHCANDCORN=1`; `cand.rs` `cell_best_r`). Among the pixels of a cell above
the gradient threshold (the same population as without it) the candidate is the one with the largest smaller
eigenvalue of the structure tensor of the central differences summed over the template's window (separable box sums);
what follows (`PHCORN`, the stereo search, the caps, the order of trial by gradient) is unchanged. Not on the GPU path.

**Semantic masks** (`SEMMASK=<file>`, `SEMKILL`; `photo/sem.rs`). The file: one ASCII line
`SEMMASK1 <cell> <W> <H> <ncam>` (cell size in raw-image pixels, cells per row and per column, cameras), then records
to the end of the file: frame time stamp in ns (u64 little-endian, the clock of the tracks file's frame times), camera
index (u8), W x H class ids (u8, row-major; cell (i, j) covers raw pixels x in [j cell, (j + 1) cell), y in
[i cell, (i + 1) cell); a pixel outside the map counts in the nearest border cell). Records in non-decreasing time; a
camera may be missing for a frame; a record matches the frame within 5 ms. `sem_frame`, called by `add_frame` right
after the front end's hook, takes the raw pixel of every observation of the new frame (as the observation log does),
and a point with one in a killed cell of a matching record is dropped: it goes into the estimator's `dead` set, its
observations leave the new frame and every frame of the window, the front end drops its template and track state
(`Photo::drop_pt`: live, on probation, being traced along its epipolar curve, stereo partner pending), and a point
kept for re-acquisition, anchored, held by a keyrig or re-hosted (`HIST`) is removed at once (as `hist_manage`
removes a keyrig's point whose template is gone) so that it is never adopted or found again; any other point leaves
at the next slide. Then the frame is solved without them. A point dropped earlier (by the gate's strikes or by a
previous map; a corner track's observations keep coming from the tracks file) is left as it is. In the front end the
candidates of new points of that frame and camera in killed cells are refused before the trial. Matcher observations
are not touched.
With `SEMSKYRHO` the sky class is judged instead (far, known, old enough points only), and with `SEMSKYIN` the sky
cells are split when the file is read into the inside of the sky (only sky within the distance given; the image's dark
rim and the grid's border do not count against it), dropped and refused outright, and its edge, judged. With
`SEMDELAY=n` the judgement of a map frame waits n frames per camera record (a labelling network running beside the
estimator): the frame's observations are kept with their raw pixels, judged when the record is applied with the
points' state of that frame, and the points to drop are dropped then; candidates are never refused in this mode.
With `SEMSTART=n` the rule leaves the filter's start alone: a map frame before the filter's first solved frame S, at
S, or before S + n is skipped entirely (decided at the map frame, in every mode), so that no label map acts on the
frames of the visual-inertial alignment.

**Live label maps** (`SEMLIVE=<command>`, `SEMEVERY=n`, `SEMSAVE=<file>`; `photo/sem.rs`, `photo/sem_live.rs`). The
records come from a label-map server running beside the estimator instead of a file (`tools/sem_server.py`, or any
program that speaks the protocol). The estimator starts `sh -c <command>` at set-up; one worker thread owns the
child's stdin and stdout, and the estimator exchanges requests and records with it through two channels. The child
first writes the file's header line (`SEMMASK1 <cell> <W> <H> <ncam>`); then, per request (little-endian: u64 frame
time in ns, u8 camera, u16 width, u16 height, then width x height bytes of the raw 8-bit image, row-major, in the
sensor's raw orientation), it writes one record exactly as in the file (u64 time, u8 camera, W x H class ids); EOF on
its stdin ends it. Map frames are the frames whose index is a multiple of `SEMEVERY` (default 20; with `SEMSTART`
those it does not skip: a skipped one is not submitted). At a map frame the
observations the records will judge are kept as with `SEMDELAY`, and the images of camera 0, then camera 1, are
submitted (the front end's level-0 images of the frame turned back into 8-bit values; read from the image source when
the front end did not run on the frame). Two ways of applying the records: with `SEMDELAY=n` (deterministic) the
record of the k-th camera of map frame F is applied exactly at frame F + (k + 1) n, held if it came earlier and waited
for there (blocking) if it has not come; no map frame is skipped (at a map frame whose previous map has not all come,
the estimator waits for it first), and with the same maps the output equals that of `SEMMASK=<file> SEMDELAY=n`.
Without `SEMDELAY` (asynchronous) the records are applied at the first frame after they arrive, and a map frame that
falls while the previous map is still being computed is skipped; the output then depends on the timing and is not
reproducible run to run. No candidate is refused in either mode. The inside of the sky (`SEMSKYIN`) is found per record
when it arrives. `SEMSAVE=<file>` writes every record received (those still on their way at the end included) to a
file of the `SEMMASK` format, in arrival order, so that a recording's maps are computed once and reused with
`SEMMASK`. A child that stops serving mid-run (its output closed, a record that does not answer its request) gives one
message; the rule then stops acting and the run goes on. At the end of the run, and when the run stops early, the
child's stdin is closed and the child is waited for. The end adds a line `SEMLIVE: map frames every n frames:
submitted, skipped while the previous map was being computed, without images; records received (after the last
frame); latency of a record (submit to arrival, wall clock) mean / largest ms, in frames mean / largest; waits and time
waited (deterministic); whether the child served to the end; its exit status`, and the `SEMDELAY` line of applied and
unapplied records also in the asynchronous mode. A server on the GPU needs more virtual address space than `run.sh`'s
default cap (`MEMCAP`, per process, inherited by the child): CUDA's set-up fails under it (e.g. `MEMCAP=16000`).

**Short tracks on semantic classes** (`SEMSHORT=<list>`, `SEMSHORTAGE=n`, default 10; with `SEMMASK`; `photo/sem.rs`).
On the classes listed, tracks are kept short instead of being dropped; these classes are never killed (they are
taken out of `SEMKILL`, which the start line says) and their candidates are not refused. Label: in `photoTrack`, after
the live points are aligned and the far cap applied, at a frame with a map of camera c, a photometric point or a corner
track with an observation of c in a cell of a listed class is labelled; a labelled point whose observations of the
matched cameras are all in other classes loses the label; the new points of such a frame are judged the same way once
made. Labels persist between maps. Cut: at every frame the front end runs, a labelled point observed in it whose track
spans n frames, counted from the frame of its first observation by the front end (the frame it was created in,
probation included; for a corner track the frame it first joined the window) to this frame inclusive, is cut: this
frame's observation is its last. At the start of the next frame, before the front end, it ends as a track the front
end loses there ends: its template goes (`drop_pt`; `last_fr` is the cut frame) and its identifier goes into `dead`.
Its observations in the window stay and are used as those of any track that has ended (admitted with all its
observations still on the frames, processed into rows when their frames leave). A labelled point is never made
dormant, so it never becomes a kept, keyrig or re-hosted point and is never found again or identified; a cut point that
already held a keyrig state leaves when its observations are gone (`hist_manage`, template gone). Successor: in the
cut frame, before the ordinary new points, a new point with a new identifier is made at the raw pixel of the cut point's
first observation of the frame (its tracking camera), from this frame's image, through the checks of a new-point
candidate (template inside the image, position, stereo search) but without the cell occupancy, the per-cell choice and
gradient threshold, the corner test (`PHCORN`; counted), the far / mono caps and the number of points wanted (it takes
the cut point's place). It is labelled. The cut frame thus holds the last observation of the cut point and the first
observation of its successor at the same pixel. One line at the end (`SEMSHORT: ...`): labels given and removed,
labelled points that ended before their cut, tracks cut (photometric, corner tracks, with a keyrig state), successors
started / not started, and per cut track the frames spanned and the observations (and their frames) that were in the
solve, i.e. raw observations of the point while admitted; observations dropped with frames that left before the
admission are not counted. `SEMSHORTLOG=<file>` writes one line per event (format in `photo/sem.rs`).

**Alignment log** (`LPALOG=<file>`, `LPALOGN=n`; `photo/lplog.rs`): every n-th frame, 20 little-endian f32 per
alignment that ran (frame, point, camera, host camera, frame of creation, outcome, zncc, rms, gradient matrix, pixel,
template contrast, distance from the prediction, the Jacobian of the estimator coordinates by the pixel). A
diagnostic: the estimate does not depend on it.

**Gate log** (`GATELOG=<file>`; `gatelog.rs`, written by the newest-frame gate of `GATEMODE=1` in `optimize.rs`): one
record of 12 little-endian f32 per observation of the newest frame the gate judges (observations of points on
probation and of keyrig points outside their gate window are not judged and not written), in the order of the
frame's observations: 0 frame id, 1 point id (as f32: exact below 2^24), 2 camera, 3 age (frame id minus
`Pt::born`), 4 raw observations of the point (`refs.len()`), 5 rows of the point, 6-7 the whitened residual the gate
judges, 8-9 the residual without the direction weight (equal to 6-7 without `PHW2`; with `PHW2GATE=1` 6-7 are these),
NaN behind the camera, 10 outcome (0 kept, 1 gated by its own residual, 2 removed because another observation of
its point in the frame was gated), 11 kind (0 photometric, 1 corner track of the tracks file, 2 matcher point, 3 a
photometric point hosted by a historical keyrig, 4 a corner track hosted by one). The end of the log has a line
`GATELOG: records ..., the newest-frame gate removed P points (O observations)`; P is the number of distinct
(frame, point) pairs with outcome 1, O the number of records with outcome 1 or 2. The counter `gated` of `brk done`
is P plus the observations the gate of the linearization refused. A diagnostic: the estimate does not depend on it.

**Health log** (`HEALTHLOG=<file>`; `healthlog.rs`, filled in `add_frame` and written by the frame loop of `main.rs`):
one text line per solved frame, from the frame the filter starts at, written after the frame's solve (including the
solve repeated after the gate), under three `#` header lines (conventions, geometry conventions, column names). Columns: 1 frame id, 2 time
(s); 3-19 the correction of the newest frame k against its inertial prediction x_pred, the state of frame k-1 as it
stood after its own solve propagated to frame k by `predict` with the estimator's inertial samples and model (biases
of that state, the calibration of the samples `imu_c`, the Earth's rate): this is the value `add_frame` gives the new
frame before its solve, and it is propagated again from the kept state only if the state of frame k-1 changed after
its solve (the count is in the end line); 3-5 dth (deg), the world-frame rotation vector with
R_post = Exp(dth) R_pred; 6 its tilt (deg), the angle between z and Exp(dth) z; 7 its yaw (deg, signed,
counter-clockwise seen from above), the twist about the world z in Exp(dth) = S Rz(yaw) with S about a horizontal
axis; 8-10 v_post - v_pred (m/s, world); 11-13 p_post - p_pred (m, world); 14-16 and 17-19 the accelerometer and
gyroscope biases after the solve of frame k minus those of frame k-1 after its solve; columns 3-19 are NaN on the first
solved frame of a start (frame k-1 was not solved); 20 |v_post| (m/s); 21-29 the newest-frame gate of the frame
(`GATEMODE=1`; the quantities of the gate log: the whitened residual the gate judges, before the gate), for all judged
observations, for the corner tracks of the tracks file (kinds 1 and 4) and for points older than 50 frames (age as in
the gate log), three numbers each: observations judged, median of |r| over those with a residual, share gated (outcome
1 or 2); NaN for an empty class (and 0 judged in a frame where the gate did not run). Computed whether or not
`GATELOG` is set, and also without the log when `TRKLOST` is on (it reads them). 30-45 the geometry of the points
of the newest frame (`healthlog::geom`, one pass over the frame's observations): the points with an observation left
in the newest frame after its gate, an age (frame id less the frame the estimator created the point in, as in the gate
log) of at least `HLAGE` (10) frames and a depth (`Pt::tri`, set by the depth search and the start, or rows in the
solve), of any kind; X is the point's position in the body frame of the newest frame's state after its solve, at the
current estimates of the point and its host (the frame's stamp; the moved pose of the rolling shutter is not
applied). 30 n_all, their number; 31 n_fin, those with an inverse distance of at least `HLRHO` (0.01 1/m); 32 n_bad,
those with an inverse distance at most 0 or not finite (the rest, n_all - n_fin - n_bad, are farther than 1/`HLRHO`);
over the n_fin points: 33-35 the quartiles of |X| (m, linear interpolation); 36-38 s1 >= s2 >= s3, the square roots of
the eigenvalues of the covariance (divided by n) of X about its mean (m); 39-41 b1 >= b2 >= b3, the same for the unit
bearings X / |X|; 42 the angle (deg, 0 to 90) between the first principal axis of X and the velocity in the body frame
(NaN below 0.05 m/s); 43 the angle between that axis and the mean bearing; 36-43 NaN when n_fin < 5; 44 n_st, the
n_fin points observed by two or more cameras in the newest frame, and 45 d_st, their median |X|; a median or quartile
of an empty set is NaN. Column 31 alone is also computed without the log when `TRKPTS` is on (`healthlog::n_fin`,
the same count). A restart (`VIASN`, `DIVV`, `TRKLOST`, `TRKPTS`, `BAJUMP`) adds a line `# restart at frame <i> (<rule>)` and the
file goes on. The end of the log has a line `HEALTHLOG: lines ...`. A diagnostic: the estimate does not depend on it.

## Start (`start.rs`)

**Alignment** (`VIA`, `VIAT`, `VIAFIT`): nothing is solved for the first k frames; at frame k the velocity and tilt of
the first frame are fitted to the corner tracks and the inertial samples; a refused alignment is tried again a few
frames later, and with the grace time from a later first frame (no pose is written before the filter starts).
**Start rules** (`VIARULE`): rule 1 starts at rest only with little parallax and a slow fit or a quiet accelerometer;
rule 2 adds a speed bound and keeps the plausible candidates for the end of the grace time. `VIASN` is a safety net
that restarts a run whose speed runs away right after the start, until a start holds (what the discarded start wrote
is dropped, so the trajectory begins later). Report: `docs/reports/startup.md`.

**Late start** (`STARTWARN`, 10 s). When the start that holds gives a first pose later than that after the run's
first frame, three lines `WARNING: ...` on stderr say how late the trajectory begins and how many restarts the start
took; printed once the start can no longer be undone (after the `VIASN` window, or at the end of the run).

**Restart after a divergence** (`DIVV=v`, off; `restart.rs`). After the `VIASN` window of a segment (at any time
without `VIASN`), a filter speed above v m/s or a non-finite state at frame i ends the segment. Its last healthy
frame h is the last frame with a speed of at most `DIVOK` (v / 2), moved `DIVBACK` (5) s earlier, never before the
segment's first pose and never more than `DIVHOLD` (60) s before i. The poses after h are removed (the last
`DIVHOLD` seconds of lines are held back while `DIVV` is on), and the run starts again from frame i with a new
estimator, alignment, grace time and `VIASN` window, at most `DIVK` (50) times. The new segment is spliced onto
the trajectory by a rotation about the vertical and a translation: its first pose at the position of the pose at h
(the motion in the gap is unknown), its heading that of the attitude at h carried over the gap by the gyroscope
(less the bias at h). Log lines `DIV: ...`; the file `<trajectory>.seg` lists the start and the segments (first and
last pose, yaw and translation, tilt disagreement at the splice, poses kept and removed, end, gap). `STATELOG` and
`FRAMETIMES` are made again at every restart and cover the last segment only. `RTS` keeps the records of every
ended segment (section "Backward smoothing"). `OBSLOG` goes on across a restart that keeps a segment: the lines of
the frames after h (up to the frame of the restart) are cut off, and the next segment continues the file; what a
discarded start of a later segment wrote is cut off as well (a discarded start of the first segment makes the file
again, as before). It ends with the observations of every frame of every segment in increasing frame order, each
frame once; the frames a segment processes before its first pose (the start's alignment) keep their lines, as in a
run of one segment. `HEALTHLOG`, `GATELOG` and `LPALOG` are opened once per process and log every attempt
(`HEALTHLOG` marks each restart with a comment line).

Both speed tests (`VIASN`, `DIVV`) assume a walking carrier, whose healthy filter speed stays well below the
thresholds; they are not suited to a platform that moves fast (a vehicle), where the thresholds would have to be
chosen for its speeds or the rules left off.

**Tracking lost** (`TRKLOST=share`, off; `restart.rs`, tested in `main.rs` after `VIASN` and `DIVV`; the first rule
that fires at a frame acts). A restart rule that does not look at the speed. Per solved frame, q is the share of the
corner tracks that the newest-frame gate rejects (outcome 1 or 2 of the gate log, the value of the health log) when at
least `TRKMIN` (20) of them were judged, else the share of all judged observations when at least `TRKMIN` were judged,
else 1 (nothing to judge); frames in which the gate did not run are left out. Tracking is lost at frame i when the
median of q over the frames of the last `TRKWIN` (5) seconds exceeds the share; the window must lie after the first
`TRKSTART` (5) seconds from the frame the filter started at in the segment (the earliest declaration is
`TRKSTART + TRKWIN` seconds after a start), and its frames must span at least 80 % of `TRKWIN`. Within `TRKSN` (15) s
of the filter's start the start was not held: it is discarded as `VIASN` discards it (what the segment wrote is
dropped, the run starts again from frame i; counted with the start's restarts, bounded by `VIASNK`). Later the
segment ends as at a divergence, except for its last kept frame h: the frame `TRKBACK` (1) s before the window's first
frame, never before the segment's first pose; the poses after h are removed, the run starts again from frame i and
the new segment is spliced on as after `DIVV`, the restarts counted against `DIVK` together with those of `DIVV`.
While `TRKLOST` is on, trajectory lines are held back for the longer of `TRKWIN + TRKBACK + 1` s and `DIVHOLD` (with
`DIVV`), and all lines of a segment for its first `TRKSN` seconds. Log lines `TRKLOST: ...` (the parameters, every
declaration, a summary `TRKLOST: done`); in the segment file a segment that ended so has the end `lost`, its
`div_frame` is i and its `div_speed` column the window's median share. Needs the newest-frame gate (`GATEMODE=1`).

**Tracking lost, points** (`TRKPTS=N`, off; the Aria profile sets `TRKPTS=10`; `restart.rs`, tested in `main.rs` after `TRKLOST`). A second criterion
for the same restart: per solved frame, n_fin is the number of points kept in the newest frame (after its gate), at
least `HLAGE` (10) frames old, with a depth and a valid inverse distance of at least `HLRHO` (0.01 1/m) (column 31 of
the health log, computed for the rule with or without the log). Tracking is lost at frame i when n_fin < N at every
solved frame of the last `TRKPTSWIN` (3) seconds, the window lying after the first `TRKSTART` seconds from the
filter's start in the segment and its frames spanning at least 80 % of `TRKPTSWIN`. What follows is that of
`TRKLOST`: within `TRKSN` s of the start the start is discarded (bounded by `VIASNK`), later the segment ends and the
run restarts (bounded by `DIVK`). Its h is placed from the start of the low stretch, not from the window: from the
window's first frame the rule walks back over the segment's solved frames while n_fin < `TRKPTSOK` (3 x N; at least
N), at most `TRKPTSLOOK` (10) s and never before the frame the filter started at; the earliest frame reached is L
(the window's first frame when the frame before it is at or above `TRKPTSOK`), and h is the frame `TRKBACK` s before
L. A count that comes back above N for a few frames ends the declaration's window but not the low stretch.
`TRKPTSLOOK=0` places h from the window's first frame. `TRKLOST` and `TRKPTS` can be on alone or together; at a frame
the first that fires acts (`VIASN`, `DIVV`, `TRKLOST`, `TRKPTS`). Lines are held back for the longer of `DIVHOLD`
(with `DIVV`) and W + `TRKBACK` + 1 s, W the longest reach of the rules that are on (`TRKWIN`;
`TRKPTSWIN + TRKPTSLOOK`). Log lines `TRKPTS: ...` (parameters, every declaration with the window's largest n_fin and,
for a loss mid-run, the low stretch's first frame L); the summary line is
`TRKPTS: done` (`TRKLOST+TRKPTS: done`, with the counts per rule, when both are on). In the segment file such a
segment ends `lost` with the window's largest n_fin in `div_speed`; with `TRKPTS` on every segment line has a 14th
column `lost_by` after `gap_s` (`share`, `points`, or `-` for the other ends) and the `# start` line counts the start's
restarts per rule. The gate is not needed.

**Accelerometer-bias jump** (`BAJUMP=d`, off; the Aria profile sets `BAJUMP=0.12`; `restart.rs`, tested in `main.rs`
after the other rules). A restart rule that looks neither at the speed nor at the points. When the cameras follow a
scene that moves with the carrier (the inside of a vehicle), tracking looks healthy, but when the scene accelerates
the filter can put that acceleration into the accelerometer bias and keep a velocity relative to the scene; the
tracking-lost rules see nothing, or only much later. An abrupt change of the bias marks the moment the states went
wrong. Per segment the rule keeps the accelerometer bias of every trajectory line as written in the line (read back
from its text, so that the rule can be reproduced from a trajectory file). At line k, d_k = |ba_k - m_k|, m_k the
per-axis median of ba over the segment's lines from `BAJWIN` (12) s to `BAJLAG` (2) s before k: in lines at the frame
spacing of the recording (the median difference of the frame times), at 10 Hz the 100 lines k - 120 ..= k - 21; an
even count takes the mean of the two middle values; d is undefined until the segment has `BAJWIN` s of earlier lines.
The rule is evaluated at the lines later than `BAJSTART` (60) s after the filter's start in the segment (the bias is
still settling before that); an alarm when d_k > d. From the alarm line the rule walks back to the latest line L with
d_L < `BAJLO` (0.05), at most `BAJLOOK` (10) s and never before the first line at which the rule is evaluated (none
found: L is the earliest line reached); h is the line `BAJBACK` (1) s before L, never before the filter's start in the
segment. What follows is a loss mid-run as for `TRKPTS`: the poses after h are removed, the run restarts from the
frame of the declaration (restarts counted against `DIVK`) and the new segment is spliced on; the rule has no start
that is not held. It is tested at the trajectory lines a frame gives, after the frame is solved and its line made;
at a frame the rules are tested in the order `VIASN`, `DIVV`, `TRKLOST`, `TRKPTS`, `BAJUMP` and the first that fires
acts; it can be on alone or with the others. Lines are held back for the longest of the hold times of the rules that
are on, for this rule `BAJLOOK + BAJBACK + 1` s. Log lines `BAJUMP: ...` (the parameters with the counts of lines,
every declaration with the alarm's frame, time and d, L and h with their frames and times, and a summary
`BAJUMP: done` with the largest d of the lines tested). In the segment file such a segment ends `lost` with the
alarm's d in `div_speed` (m/s^2, not a speed); with `BAJUMP` on every segment line has the 14th column `lost_by`
(`bias` for this rule). The Aria profile's level is well above what d reaches in normal operation. With `BAJUMP=0`
nothing is kept or tested and the output is that of a run without the rule.

`srif bajump <trajectory> [<segment file>]` applies the same rule (the same code) to a trajectory written by the
filter, per segment of its segment file (default `<trajectory>.seg`; segments by their first and last time; without
the file the whole trajectory is one segment), with the parameters of the environment (`BAJUMP` 0.12 when unset). It
prints per segment the largest d after `BAJSTART` and the first alarm with its time, d, and the times of L and h (the
rest of a segment after an alarm is not examined: the filter would have restarted). It takes the filter's start in a
segment to be the segment's first line, which it is when the grace time `VIAT` is on (run.sh sets it) and the first
segment has no frames filled in before `START`.

**Start fix at rest** (`RESTPH=1`). When the filter starts at rest (no parallax, or a quiet accelerometer at the end
of the grace time), the photometric front end makes and follows no point until a frame's inertial samples show
motion (largest rate less the gyro bias above `RESTW`, or accelerometer sd above `RESTA`), at most `RESTMAX` s. Points
made while the device stands still have no parallax for their distance; on sequence_4_2 (night, 2.5 s of rest after
the start) such points made the run diverge, and with the fix it runs to the end. The corner tracks are used as
before. Log lines `RESTPH: start at rest ...` and `RESTPH: released at ...`. Not the default; the start test with it
off and on is in `docs/reports/one_crate.md`.

## Calibration states (`calx.rs`, `cal.rs`)

Behind the camera extrinsics, the dense block can hold the intrinsics of each camera (as a shift of the observation:
`z(K0 + dK) = z(K0) + Gz dK`, `Gz` taken at the predicted position), the gyroscope and accelerometer matrices, the
time offsets of the samples, and for timed cameras their time offset and readout. Each has VI-BA's prior and random
walk. The safe start (`CALHOLD`, `CALHOLDBG`, `CALOPEN`, `CALFCPL`) holds them at the factory values for the first
seconds and opens them gradually; without it a start can run away when the gyroscope matrix is a state. The run's log
ends with every state, its sigma and its largest correlations; `STATELOG` logs them per frame. Note: the sigmas are
several times too small on real data, because the residuals are correlated from frame to frame (`RESCORR=1`). Reports:
`docs/reports/calibration_thermal.md`; not with lifted points.

**Consider states** (`CONS=<tokens>`, `CONSBETA`, `CONSLOG`; `cons.rs`). The calibration blocks named in `CONS` stay
in the filter with their prior and walk, so their uncertainty widens everything that depends on them, but the filter
does not update them (the Schmidt filter; `CONSBETA=b` gives them a share b of the update, the partial update of
Ramos and Brink). Two rules: in a solve they are free and their values are put back after it (the other variables
take the Schmidt step); and around every slide the marginal of the calibration columns is taken at its start and at
its end, and the first rows of the dense block are rewritten (in double) so that the considered columns keep the
covariance and mean they had before the slide, with the rest of the joint (the other columns, and the regression of
the calibration on them) unchanged. With `CONSBETA > 0` their values then move by that share of what the slide would
have taught. Columns no row involves (a frame's velocity and biases while its inertial factors are raw) take no part;
a block that is rank-deficient otherwise is left as it is and counted (`CONSLOG` lines, and one message at the first).
Known approximations: the prior rows of live points keep what they hold on the considered columns until the point is
eliminated (then it enters the block and is taken out at that slide; the points of historical keyrigs live long);
`CONSBETA` is one number for the run; whole tokens only, no directions within a block; the safe start (`CALHOLD`,
`cal_inflate`, the walk) acts outside the bracket and is kept. Design: `consider_rts_design.md` (estimator
directory, `report/`). Not with lifted points or on the GPU. Unit tests in `cons.rs` (against the covariance-form
filter); not yet run on recordings.

## Inertial model

**The Earth's rotation** (`EARTHLAT` and `EARTH*`; `nav.rs`): the world frame is fixed to the Earth; the gyroscope
model subtracts the Earth's rate (vertical component from the latitude; the horizontal one when north is given) and
the Coriolis term can be added. The profile uses the vertical component (`docs/reports/earth_rotation.md`).

**RC pre-integrator** (`PREINT=1`; `pre/`): VI-BA's pre-integration (closed-form steps, Jacobians, all
calibration parameters of the measurement model) as the inertial factor between frames, with the further IMU fields
`gs g2 ao gn an` as optional states. Combinations refused: `ao` with `gm` or `am`. Report: `docs/reports/preintegration.md`.

## Historical keyrigs (`hist.rs`, `HIST=1`)

When the keyframe of the window is eliminated, its pose can stay as a dense variable (a keyrig, at most `HISTN`, one
per cell of viewing direction and place) together with the points it hosted, held in a chart fixed to its body. A
point observed again (by its identifier, or found by the front end's search from the predicted place) becomes an
observation between the new frame, the point and the keyrig: after a turn made in place it ties the frames after the
turn to the keyrig before it. Re-acquired points are exempt from the residual gate for `HISTGATE` frames. The
simulation mode `spin` exercises it. Report: `docs/reports/reacquisition.md`. Not with lifted points or on the GPU.

## Matcher rigs and matcher observations (`mr.rs`, `MR=1`)

The way to give the filter a correspondence it did not track itself ("this pixel of a frame 13 s ago and this pixel now
show the same scene point"). Input: a match file (`MRSRC=file:<path>`; nothing in the code is specific to the matcher
that wrote it): lines `Q <frame>` (query frames), `S <frame> <n>` (stereo matches of a query frame), `P <partner>
<query> <cp> <cq> <n>` (matches between two query frames), pixels of the raw images.

- **Matcher rig**: a query frame is made a keyframe and, when it leaves the window, a historical keyrig marked as a
  matcher rig (one per cell; at most `MRN`; they do not count among the `HISTN` keyrigs). By default it keeps none of
  its frame's photometric points (`MRPHPTS=1`: it does).
- **Point from a pixel**: a matched key point of a partner rig becomes a point hosted in the rig, its depth from the
  rig's stereo match where the file has one within `MRSTGATE` px of the epipolar curve, else with a prior of relative
  sd `MRRHOSD` (`hist.rs` `hist_anchor_px`).
- **Matcher observation**: the matching pixel of the query frame, an ordinary observation of weight `SIGPX / MRSIG`,
  gated before (`MRGATE`, `MRMINH`, `MRRATIO`, `MRMAXP`) and after the solve like any other (no `HISTGATE` exemption).
  Its weight is a scalar, as for every observation.
- **Switch by track length** (`MRAUTO=<T>`, `mr.rs` `trk_frame`; off: always active): per frame, after the front end
  and before the deliveries, the mean age (frame minus the frame the front end made the point in; 0 for a new point)
  of the front end's photometric points observed in the frame, per camera and over both (a point once), without
  points found again in this frame; smoothed exponentially over `MRAUTOTAU` s, starting `MRAUTOTAU` s after the first value (at the start every
  point is young). The rigs are active while the
  smoothed value over both cameras is below T and turn off above `MRAUTOHYS` x T (not active until the statistic has
  a value). Not active, `MRAUTORIG=1`: a query frame is still a keyframe and a matcher rig, only its deliveries are
  suspended; `MRAUTORIG=0`: the frame is taken out of the schedule (a run never active equals a run without `MR`).
  `TRKLOG=<n>` logs the statistic (and the corner tracks' mean age since first observation); the final lines give
  frames active / not active, switches and suspended or dropped queries.

**Known gaps** (to be revisited; `docs/parked.md` section B2):
- the matches are taken as available at the query frame: zero delivery delay (the ceiling of a matcher thread);
- the rig-side rows of a point made from a rig's pixels have no intrinsics columns and no parasitic-light shift;
- the GPU paths do not know the matcher points;
- matcher observations are written as kind 1 in the observation log.

Last measured (LoMa returns only): night +2.7 (inside the run-to-run spread), day -2.5 / -4.9: not the default
(`docs/reports/low_light_execution.md`). With the switch (2026-11-29, `MRAUTO=9 MRAUTOTAU=30`, active in about half
of the night, almost never by day; 4 samples at night): sequence_4_11 87.0 against 81.8 default and 83.8 always
active, sequence_4_10 88.2 against 83.7 and 86.3 (overlapping); by day the rigs alone (`MRAUTORIG=1`, deliveries
suspended) still cost on sequence_1_20 (61.5 against 64.3, 2 samples). The 5 s default smoothing does not separate
night from day (outputs `experiments/.../real/out/mrauto`).

## The rig and the observation time (`rig.rs`, `timing.rs`)

The cameras are a rig of up to `MAXCAM` = 8, described by configuration: per camera its calibration (Aria
Fisheye624 or Kannala-Brandt), extrinsics, image stream, the records of a stream not triggered with the frames,
shutter (global or rolling, either row direction), readout, time offset, time model, the window of its observation
times, and for each of extrinsics, intrinsics, time offset and readout whether it is a state. A rig file
(`RIG=<name>`: `rigs/<name>.rig`, built into the binary, or `<RIGDIR>/<name>.rig` with `RIGDIR` set; or `RIG=<path>`) is `KEY=value` lines put into the environment unless already set, so any
key can be overridden for one run; `$VAR` is expanded, `${VAR:-default}` with a default when VAR is unset or empty
(`aria_rgb.rig`: `CAM2_CAL=${RGBCAL:-vrs:rgb}`, `CAM2_RECORDS=${RGBCSV:-vrs:rgb}`: the side files when given, else
the `.vrs`). Without a rig file the rig is built from the plain switches
(`PHCAMS`, `PHCAL`, `PLS*`, `RGB*`, `CAL`) and computes the same numbers.

Every observation's time against its frame's stamp is

    tau = (stamp_c - stamp_frame) - offset_c + (row / H - 1/2) readout_c   (+ the parasitic-light term)

evaluated through one motion table per frame (`Win::frame_tab`, `rs.rs`: the inertial samples integrated backwards and
forwards from the stamp over the union of the cameras' windows). Per camera `CAM<k>_TIME`: `stamp` (at the frame's
stamp), `shift` (the measurement shifted by the displacement over tau, no time columns: the parasitic-light model),
`pose` (the residual at the moved pose, with columns on the pose, extrinsics and time states) or `full` (also on the
frame's velocity). A time outside its camera's window is refused when it joins and makes the residual unusable when a
state moves it there (line `TIMING:` at the end, which also counts evaluations beyond the inertial samples at the
ends of a recording).

Per camera k (`CAM<k>_`): `NAME`; `CAL` (`phcal:<line>` of `PHCAL`, a file with lines `K` or `B`, `E`, `S`, `T`, or
`vrs:rgb`: the RGB camera's text made from `PHVRS`); `STREAM` (`slam`, `vrs:rgb`, `png:<dir>`); `RECORDS` (`t_ns,
exposure_s,gain` lines, or `vrs:rgb`), `LEAD` (ms), `STEP` (every k-th record), `TEMAX` (ms: records exposed longer
are not used); `SHUTTER`; `READOUT`, `OFFSET` (ms); `TIME`; `TMODEL`; `PLS`, `EXPO`; `WIN` (min,max ms or `auto`);
`STATES` (letters r t i o u) with `ROTSIG TRSIG OFFSIG OFFRW ROSIG RORW`; `CHART`; `FE` (`slam`: cameras 0 and 1,
`aux`: a camera that follows points of the pair and makes its own, with `USE N LEV W DEC HOST TRY MAXR THMAX ANCHOR
PARTNER`, `none`); `DIAG` (its residuals by motion blur). The simulation: `SIMNCAM` cameras, `SIMCAM<k>_DT TD RO
ROLL`. Report: `docs/reports/general_rig.md`.

Not general yet: more than two primary cameras (stereo, cross-follow and re-acquisition are written for the pair);
cameras 0 and 1 from calibration files of their own; the GPU paths with more than three cameras, a moved-pose camera
or an auxiliary camera (refused); lifted points with a moved-pose camera (refused); a time state in the `shift` form;
per-camera blur weights.

## The RGB camera (`RGB=1`)

The Aria RGB camera (1408 x 1408 JPEG at 10 Hz, rolling shutter, its own stamps) as camera 2 of the rig: an
auxiliary camera of the front end (`RGBUSE` 1: points of the SLAM cameras followed into it; 2: points made on it and
observed in both SLAM cameras) and a `full` camera of the estimator (each observation at the frame's state moved to
its row time). What row y shows is taken at `t = stamp - RGBTD + (y / H - 1/2) RGBRO`; the stamp marks the first row,
the centre row is 2.5 ms after it (the images' own measurement, on both pairs of glasses), so `RGBTD=-2.5`; the factory
calibration in the `.vrs` says 0. Its extrinsics and focal length must be states (`CAL` + `r2t2i2`; without them RGB
hurts).

Side data: the calibration (`RGBCAL`) and the stream's records (`RGBCSV`) are read from files when given, else made
from the recording `PHVRS` by `srif_vrs::rgb` (the factory calibration JSON rescaled to the recorded image, and the
records of camera-rgb: byte for byte the files of the Python scripts `rg_cal.py`, `rg_meta.py`); `srif-vrs rgb-side
<file.vrs> <prefix>` writes them. Images exposed longer than `RGBTEMAX` ms are not used: at night every image is
(the camera then stays configured without observations, its states keep their priors), by day 0-6 %.

Recommended setting (profile `aria_rgb`; `docs/reports/rgb_camera.md` section 9): better on set 1 than without RGB, five
study recordings 88.6 against 84.9, about +80 % time per frame. Not the default. Not on the GPU, not with lifted points.

## Backward smoothing (`rts.rs`, `smooth.rs`, `RTS=<file>`)

A smoothed trajectory after the run, at the filter's own linearization points. With `RTS=<file>`, at the end of
every solve the normal equations at the final estimates (points eliminated) are linearized once more and kept with a
map of their columns; when a frame leaves in the slide that follows (eliminated, made latents, or adopted as a
keyrig: then its velocity and biases leave and its pose stays) and when a keyrig is eliminated, its linearized
conditional given the variables that remain is written: `e0` (the step it would still take) and `S` (how it follows
the others), with the latents, the considered columns of `CONS` and the variables already recorded from the same
solve marginalized, in double. The filter's elimination (`POL`, latent compression) is not used for them, and the
estimate is the same with and without the switch (one more linearization per solve). Every calibration step (the
walk in `cal_walk`, and the release of the safe start in `cal_inflate`) writes a calibration record as well: the old
copy of the calibration given the new copy, the keyrigs and the block frames, from the stack the step eliminates the
old copy from; frame records carry the epoch (newest frame) of their solve. Then

    srif smooth <records> <causal trajectory> <out> [<calibration table>]

reads the records from the last to the first: each smoothed state is its stored state plus `e0 + S dr`, `dr` how far
the variables it was conditioned on ended from their stored values (the final record starts it; a frame adopted as a
keyrig takes the keyrig's smoothed pose). The calibration is smoothed with its walk, one value per epoch, each
calibration record giving the epochs before it, from the final record's values back. A state of `calx.rs` under the
safe start's hold or opening is carried back unchanged through that phase (the hold and the opening walk are devices
of the safe start, not knowledge about the calibration), and the other columns of such a record are conditioned on
it at its carried value. A calibration record without a conditional carries the calibration back unchanged
(counted). The output has the causal trajectory's lines and format: the smoothed state where a frame has a record
with a conditional (or is in the window at the end), the causal line otherwise (the frames before the start, a frame
that left without a solve of the newest frame); the counts go to stderr; the optional table has per calibration
record the causal and the smoothed entry of every column.

Runs of several segments (restarts after a divergence or a loss of tracking, `<trajectory>.seg` with more than one
segment): such a restart keeps the ended segment k's records as `<file>.seg<k>` with the map of the segment's world
into the trajectory's frame at full precision (the segment file prints it rounded), and the next segment writes
`<file>` anew (files `<file>.seg<k>` of an earlier run are removed when the run starts). `srif smooth` then smooths
each segment with its own records (`<records>.seg<k>`, `<records>` for the last) and maps its smoothed states into
the trajectory's frame by that map before writing them, on the lines of the segment's time range only. An ended
segment has no final record, and its records go on past its last kept frame h up to the frame of the declaration:
its pass is cut at the record with which h left the window or was adopted as a keyrig, every record after it is
ignored, and the pass starts there as if the run had ended at that record's solve (h takes its stored state plus
`e0`, every variable of the record's R its stored value, which also becomes the smoothed state of a frame of R whose
time is known from the file). When h's record has no conditional or is missing, the pass starts from the frame record
with a conditional of the latest frame before h (stderr says so). The calibration of the cut record is taken as the
final one; the optional table has a part per segment (`# segment k`; `srif bridge` reads the inertial
calibration states across the gaps from it, section "Bridging the gaps of a run"). A missing `<records>.seg<k>`
leaves that segment causal. A run of one segment writes the same records and gives the same output as before; the
records of a run of several segments carry a record kind (6, the map) that earlier binaries do not read. Approximate by design: what
later frames say about a frame only through points that outlive it, or through the latents, is lost (both are
marginalized in its record; the points of keyrigs are covered, the keyrigs are variables); no covariance. File format
(version 2): `rts.rs` (about 8 bytes x 15 x the columns of the solve per frame, and 8 bytes x the calibration columns
x the dense columns per calibration step). Design: `consider_rts_design.md` (estimator directory, `report/`, sections
3 and 8). Not with lifted points or on the GPU. Unit tests in `rts.rs` and `smooth.rs` (the conditional against dense
algebra; a linear chain against batch least squares, also with a random-walking parameter in the measurements,
whose smoothed walk equals the batch solution; the same chain through an artificial phase, the flagged columns
carried and the others conditioned on them; the pass of an ended segment, cut at a frame's record, equals the batch
solution of what the filter knew at that record's solve).

## Bridging the gaps of a run (`bridge.rs`, `srif bridge`)

    srif bridge <tracks.txt> <trajectory> <out>
    srif/bridge.sh <tag> <seq> [KEY=value ...]       # on <out dir>/<seq>_<tag>.txt in the environment of run.sh

A run of several segments (`<trajectory>.seg`: restarts after a divergence or a loss of tracking, each segment in its
own world placed by the restart's splice) is joined into one trajectory in one world: every gap is bridged with the
inertial samples alone, conditioned exactly on both ends, and the next segment (with all later ones) is rotated about
the vertical and translated onto the bridge's end. The causal trajectory and the smoothed one of `srif smooth` both
work (the smoothed one has the same `.seg`).

**The model is the filter's.** The setup is the one of `srif real` (`io::load_rig`, `timing::setup`, `calx::load_raw`,
`cal::setup`) from the same environment, without images and label maps: the inertial samples of every frame interval
and their time convention (the tracks file, or the raw samples cut at the time offsets with `IMURAW`), the noise
densities (the tracks file's `N` line times `NOISE`, `NA`, `NG`), the bias walks `BAW`, `BGW`, gravity `GRAVITY`, the
Earth's rate `EARTH*`, the pre-integrator `PREINT`; every frame interval is integrated by `nav::predict` and
`nav::transition` with the samples compensated by the calibration (`Win::imu_c`). `srif/bridge.sh` gives the bridge the
environment that `run.sh` gives the run (it runs `run.sh` itself, with `tools/bridge_bin.sh` in place of the estimator
binary, the evaluation off and a temporary output directory); give it the run's own arguments. The
log (`<out>.log` with bridge.sh) prints the inertial settings, to be checked against the run's log. Output keys of the
run (`OBSLOG`, `HEALTHLOG`, `RTS`, the other `*LOG` keys) are ignored: no file of the run is written.

**One bridge.** b is the previous segment's last kept pose h, or `BRGBBACK` seconds before it; c is `BRGCDELAY`
seconds after the next segment's first pose c0 (at most 1 s before its end). Frames 0 .. N: b, the frames between (the
previous segment's lines after b, the recording's frames of the gap, the next segment's lines up to c), c. Known
exactly: the full state at b; at c, from the next segment's state in its own world, what does not depend on that
world: the velocity in the body frame (3), the direction of gravity in the body frame (2: its components along two
directions orthogonal to it), the two biases (6), 11 conditions; no prior at either end. The estimate is the most
probable trajectory given the samples, the noise densities and the bias walks: an iterated smoother. At the current
trajectory xh (first: predicted forward from b), per interval f_k = predict(xh_k) with its covariance Q_k, Phi_k the
transition at xh_k, d_k = xh_{k+1} [-] f_k; forward m_{k+1} = Phi_k m_k - d_k, P_{k+1} = Phi_k P_k Phi_k' + Q_k from
m_0 = 0, P_0 = 0; at N r = z - h(xh_N) - H m_N, S = H P_N H', lambda_N = H' S^-1 r; backward lambda_k = Phi_k'
lambda_{k+1}, delta_k = m_k + P_k lambda_k, xh_k <- xh_k [+] delta_k. P is never inverted; the smoother's algebra is in
double. The iterations stop when the largest position change is below `BRGTOL`, at most `BRGMAXIT`; `BRGITER=1`
writes the first iterate (the single linearized pass), the iterations still run for the comparison. At the first
iterate, chi2 = r' S^-1 r (11 degrees of freedom) tests the two ends against each other. The placement's covariance is
the posterior at c, P_N - P_N H' S^-1 H P_N, projected on the position and the heading (rotation about the vertical).

**The barometer** (`BRGBARO`). The barometric height at a time is that of the standard atmosphere, 44330 (1 -
(p / 101325)^0.1903) m, of the median pressure p of the samples within `BRGBAROWIN` seconds either side (the raw
pressure has pulses lasting a second or two; only differences are used); the measurement is dz_baro = height(t_c) -
height(t_b) between the two ends the bridge ties. The world's z is up (gravity is (0, 0, -g)), and b is exact, so the
bridge's vertical displacement is p_N.z - p_0.z with its error coordinate the z position at N. The bridge is first
solved as above, without the barometer: its displacement dz_bridge and the posterior standard deviation sd_z0 of the
placement's z give the test, the innovation dz_baro - dz_bridge and the innovation in standard deviations (dz_baro -
dz_bridge) / sqrt(sd_z0^2 + `BRGBAROSD`^2); a bridge that has gone wrong disagrees with the barometer by many standard
deviations, and the `.brg` flag gets the word `baro` from `BRGBAROFLAG` on. Then (`BRGBAROUSE=1`) the same smoother is
solved again with the terminal measurement extended by one scalar, noisy row: z_12 = dz_baro, h_12(x_N) = p_N.z - p_0.z,
H_12 = e_z' on the position at N, so that r = z - h(xh_N) - H m_N has 12 rows and S = H P_N H' + R with R zero for the
11 exact rows and `BRGBAROSD`^2 for the new one; lambda_N = H' S^-1 r and the backward pass, the iterations, the
convergence test and the posterior P_N - P_N H' S^-1 H P_N (which now includes the barometer) are as above. The 11 end
conditions still hold exactly; to first order the vertical placement moves by sd_z0^2 / (sd_z0^2 + `BRGBAROSD`^2) times
the innovation, and the horizontal position and the heading only through their posterior correlation with z. This
second solve gives the trajectory and the placement; nis stays the chi2 of the 11 conditions of the first solve. When
fewer than 10 samples lie in a window at either end the bridge is solved without the barometer (`few`).

**Retries of an inconsistent bridge** (`BRGCHI2`, `BRGRETRY`). An end state can be wrong: typically the previous
segment's last seconds, when the filter was already going wrong before the rule that ended the segment placed its last
pose. The bridge is then far off, and its two tests show it: a large nis, the barometer many standard deviations away.
A solve (the solve without the barometer, with its barometer's test) is inconsistent when its nis exceeds `BRGCHI2`, or
when the barometer's test was made (a file, enough samples at both ends) and |baro_innov_sd| >= `BRGBAROFLAG`.
Consistent bridges also lie well above the nominal chi2 quantile (the end states are estimates treated as exact), so
the default `BRGCHI2` was chosen empirically, well above that quantile. Per gap the base (the bridge as above) is solved
first; when it is consistent nothing else happens. When it is not, the tries of `BRGRETRY` are solved in order, each a
complete solve: its b `back` seconds before the base's (the previous segment's lines after it then carry the bridge's
states), its c `delay` seconds after the base's, its own nis and its barometer's test between its own two ends. The
first consistent one is used for everything: the states written, the replaced lines, the placement, and the second solve
with the barometer when that is applied. A try that cannot be made is skipped: its b before the previous segment's
first pose plus 1 s or before the previous bridge's c, or its c beyond the next segment's last pose or beyond the next
bridge's start (as the next bridge's base places it). When no try is consistent the base is used and the flag gets the
word `fail`. stderr has one line for every gap that needed tries: the base and every try made or skipped (back, delay,
b, c, nis, the barometer's test, consistent or not, why skipped) and the one used. With `BRGCHI2=0` the output is the
one without retries.

**Calibration across the gap** (`BRGCAL`). The inertial calibration states of the run (`CAL` tokens `gm`, `am`, `td`,
`ta` and the further RC fields) are read from the table of `srif smooth` (`BRGCALTAB`; the part of the segment of b and
of the segment of c, the last row at or before the time; `BRGCALCOL=s` the smoothed column), and every frame interval
uses them at its middle: interpolated linearly in time between b and c (`interp`), b's values (`hold`), or none
(`off`). Without a table, or when the table has no values for an end, the gap is bridged with `off` (a warning; the
`.brg` says `off!`). The values used at b and c are printed. `CALMEAN` is not supported.

**Output.** `<out>`: one line per frame from the first pose to the last, the format of the trajectory (lines not
changed are copied as they are): the segments' lines, moved; per gap the bridge-only lines (the bridge's state,
0 observations, 0 points, 0 gated, the run time of h); the lines of the next segment between c0 and c, and with
`BRGBBACK` the previous segment's lines after b, carry the bridge's state and keep their counts (replaced). Segments
left out (`BRGDROP`) have no lines; a trajectory of one segment is copied. `BRGDROP=auto` applies two rules. The
leading rule: a first segment shorter than `BRGDROPLEAD` is left out (a segment that ended within the filter's start
phase, the calibration's hold and opening, about the first minute, has not settled, and an exact condition on its last
state harms the bridge), and so is every following segment shorter than `BRGDROPLEAD`, up to the first segment of at
least `BRGDROPLEAD`, which becomes the first kept segment even when it is shorter than `BRGDROPLEN` (nothing is kept
before it, so it is not an inner segment); a short second segment after a short first one is thus a leading candidate,
left out when it too is below `BRGDROPLEAD`. The last segment is never left out by this rule; when no segment reaches
`BRGDROPLEAD` the leading rule keeps them all (stderr says so); `BRGDROPLEAD=0` switches it off. The inner rule: the
segments after the first kept one and before the last that are shorter than `BRGDROPLEN`; without a leading segment left
out this is the rule alone, as before. After leading segments are left out the output begins with the first kept
segment's first pose, in its own world as the input places it, with no bridge before it, and neither the leading
segments' lines nor those of the gap after them are written (stderr and a comment line of the `.brg`: `# leading
segments left out: <indices> (t <first> .. <last>), <n> lines not written`). The same happens when an explicit
`BRGDROP` list names segment 0. The line indices of the `.brg` (line_first, line_last) are those of
the output as written. `<out>.brg`: one line per bridge, the
columns in its header (the first 19 are: gap t_b t_c0 t_c line_first line_last n len_s disp_h disp_z yaw_deg sd_h
sd_yaw_deg nis res_v res_g replaced dropped flag; `nis` is the chi2 above; then t_h, replaced_b, the iterations, the
first iterate against the last, the placement's standard deviations and correlations, the tilt and velocity left at c
after the move, the bias residuals, the calibration mode; then the barometer's six: baro_dz (m), bridge_dz (m, the
solve without the barometer), baro_innov (m), baro_innov_sd, baro (`used`, `test` with `BRGBAROUSE=0`, `few`, `-`
without a file) and sd_z0 (the vertical standard deviation of the placement without the barometer; sd_z is the final
one); then the retries' five: tries (the solves made for the gap, skipped tries not counted; 1: the base only),
retry_back and retry_delay (the seconds the solve used adds to `BRGBBACK` and `BRGCDELAY`; 0 0: the base), nis_base and
baro_base (nis and baro_innov_sd of the base; `-` without the barometer's test); every other column, t_b and
replaced_b included, is of the solve used; flag: `ok`, `check` or `noconv` as above, with `,baro` appended (or `baro` in
place of `ok`) when |baro_innov_sd| >= `BRGBAROFLAG`, and `,fail` appended (or `fail` in place of `ok`) when the solve
used is inconsistent: no try consistent, or no tries). Without `BRGBARO` the output is the one without the barometer,
its columns `-`. Unit tests in
`bridge.rs` (noise-free samples: the truth and
the far world's heading and translation; noisy samples: the end conditions hold, the gap closer to the truth than the
forward integration; one pass against the conditional mean by dense algebra, also with the barometric row and its
posterior; a gyroscope matrix changing across the gap: `interp` recovers the truth, `hold` does not; the table's
reading; the barometric row on noise-free samples: a consistent height change moves nothing, an offset moves the
vertical placement by the Kalman gain with the 11 conditions exact, a very large `BRGBAROSD` gives the solve without
it; the median height of a window; leading segments left out below `BRGDROPLEAD`, a first segment above it unchanged,
a short second segment as a leading candidate or as the first kept segment; the retries' choice (the base consistent,
the first try, a later try after a skipped one, none consistent, the barometer alone, `BRGCHI2=0`) and the parsing of
`BRGRETRY`; a run of two segments whose first one is wrong over its last seconds: the base inconsistent, the try 3 s
back used with its t_b and replaced lines, a try that cannot be made skipped, `BRGCHI2=0` and no tries giving the
base).

## Single precision, GPU, `.vrs`

`--features f32` makes `Real` f32 (also in the GPU kernels); time stamps, file parsing and formatting, the random
generator, the camera models of `srif-models`, the total cost of a solve, the dense step's factorization and the
symmetric eigen-decomposition stay in double; tolerances that assume the precision are written `prec!(double,
single)`. `--features cuda` with `GPU=1`: the front end, solve and slide on the device (`srif/gpu/README.md`); the
front end on the device reproduces the CPU's bits with `PHPRE=0`. `--features vrs`: images from the `.vrs` with Meta's
VRS library, pixel- and trajectory-identical to the PNG folders (`srif/vrs/README.md`).

## Tests

- Unit tests (`cargo test --lib`, above): Jacobians against central differences (observation, timed cameras,
  keyrigs, points made from a rig's pixels, inertial and calibration columns), the vector paths against the scalar
  ones, the cross-blurred alignment, the rig's tokens, the semantic mask file (parser, cell lookup at the borders,
  time matching).
- `srif selftest`.
- The regression suite `srif/regress.sh [quick|full]` (unit tests of every crate in both precisions, 300-frame runs
  of R_01_easy in many configurations against stored references, among them the default itself (run.sh with the Aria
  profile on R_01_easy, run.sh on TUM-VI room1), simulations, thread independence, the GPU against
  the CPU; references `srif/regress/*.ref`).
