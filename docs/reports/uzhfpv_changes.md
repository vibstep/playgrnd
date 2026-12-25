# UZH-FPV: what the data set added, and how to get the result again

On the sixteen UZH-FPV sequences with public ground truth this folder gives 0.445 % relative translation error and
0.0154 deg/m rotation error on the leader board's measure, over the samples of all sixteen (runs of 2026-12-03),
with nothing taken from later than the frame at hand; with the preparation of the tracks made from the whole
recording (`CAUSAL=0`, runs of 2026-12-02) 0.448 % / 0.0154 deg/m. On the leader board of 2026-12-01 that is
between the first entry (0.375 % / 0.017 deg/m) and the second (0.457 % / 0.018 deg/m). The board's figures are on
its own six sequences, whose ground truth is not public, and no sequence was held out here:
[uzhfpv.md](uzhfpv.md), section 5, has the comparison and what it is worth.

This page lists everything the data set added to the folder, against the tree before it (baseline n.1): the result
to expect (section 1), the settings (section 2), the code (section 3) and the commands (section 4). All of it is
behind options that only a UZH-FPV sequence sets; what a run on LaMAria or TUM-VI sees of it is at the end of
section 3. The measurements behind each change are in [uzhfpv.md](uzhfpv.md), sections 3 and 6.

## 1. The result

`srif/eval_uzhfpv.sh all`: each sequence from 1.2 s after its first image to the end of the recording, one
profile, a causal estimator on tracks prepared causally (section 2), no loop closure. The right half is
`srif/eval_uzhfpv.sh all CAUSAL=0`, the tracks prepared with the whole recording in hand and each run ending at
the landing. Translation error in %, rotation error in deg/m, means over the sub-trajectories of 40 to 120 m.

| sequence | samples | translation | rotation | ATE se3 | `CAUSAL=0`: samples | translation | rotation | ATE se3 |
|---|---|---|---|---|---|---|---|---|
| outdoor_forward_1 | 4252 | 0.442 % | 0.0117 deg/m | 0.233 m | 4252 | 0.422 % | 0.0115 deg/m | 0.213 m |
| outdoor_forward_3 | 9959 | 0.365 % | 0.0068 deg/m | 0.317 m | 9959 | 0.361 % | 0.0072 deg/m | 0.307 m |
| outdoor_forward_5 | 1458 | 0.504 % | 0.0138 deg/m | 0.167 m | 1458 | 0.485 % | 0.0123 deg/m | 0.121 m |
| outdoor_45_1 | 1644 | 0.769 % | 0.0226 deg/m | 0.232 m | 1644 | 0.767 % | 0.0221 deg/m | 0.226 m |
| indoor_forward_3 | 5199 | 0.322 % | 0.0145 deg/m | 0.264 m | 5199 | 0.322 % | 0.0123 deg/m | 0.279 m |
| indoor_forward_5 | 404 | 0.747 % | 0.0195 deg/m | 0.119 m | 404 | 0.639 % | 0.0303 deg/m | 0.164 m |
| indoor_forward_6 | 3000 | 0.755 % | 0.0205 deg/m | 0.435 m | 3000 | 0.760 % | 0.0187 deg/m | 0.420 m |
| indoor_forward_7 | 6786 | 0.581 % | 0.0259 deg/m | 0.331 m | 6786 | 0.604 % | 0.0266 deg/m | 0.327 m |
| indoor_forward_9 | 2251 | 0.398 % | 0.0149 deg/m | 0.140 m | 2251 | 0.481 % | 0.0180 deg/m | 0.190 m |
| indoor_forward_10 | 2507 | 0.589 % | 0.0108 deg/m | 0.236 m | 2507 | 0.552 % | 0.0155 deg/m | 0.236 m |
| indoor_45_2 | 4554 | 0.312 % | 0.0107 deg/m | 0.180 m | 4554 | 0.310 % | 0.0096 deg/m | 0.178 m |
| indoor_45_4 | 3578 | 0.442 % | 0.0159 deg/m | 0.148 m | 3578 | 0.447 % | 0.0160 deg/m | 0.149 m |
| indoor_45_9 | 1631 | 0.514 % | 0.0258 deg/m | 0.180 m | 1631 | 0.551 % | 0.0259 deg/m | 0.184 m |
| indoor_45_12 | 2472 | 0.444 % | 0.0191 deg/m | 0.141 m | 2371 | 0.444 % | 0.0178 deg/m | 0.123 m |
| indoor_45_13 | 3322 | 0.285 % | 0.0158 deg/m | 0.139 m | 3227 | 0.283 % | 0.0151 deg/m | 0.134 m |
| indoor_45_14 | 3739 | 0.353 % | 0.0183 deg/m | 0.187 m | 3739 | 0.350 % | 0.0179 deg/m | 0.182 m |
| outdoor, the four (`tools/uzhfpv_pool.sh rel outdoor`; `... batch outdoor`) | 17313 | 0.434 % | 0.0101 deg/m | | 17313 | 0.425 % | 0.0101 deg/m | |
| indoor, the twelve (`... rel indoor`; `... batch indoor`) | 39443 | 0.450 % | 0.0177 deg/m | | 39247 | 0.458 % | 0.0177 deg/m | |
| **all sixteen** (`... rel all`, the last line of `eval_uzhfpv.sh all`; `... batch all`) | 56756 | **0.445 %** | **0.0154 deg/m** | | 56560 | 0.448 % | 0.0154 deg/m | |

Per sequence the two differ by a few hundredths of a percent in both directions, the size of change that any other
set of tracks makes. indoor_45_12 and _13 have more samples by default because their ground truth goes on after
the landing. [uzhfpv.md](uzhfpv.md), section 6, has how each causal piece works and what was tried on the way.

**Checked from a clean clone.** On 2026-12-02 a clean clone of the folder as it was then (what is now `CAUSAL=0`)
was built with the command of section 4 and `eval_uzhfpv.sh` run on the sixteen sequences, with an empty
data root and an empty work directory, the data converted again from the archives (two hours on the 4-core machine
of these runs, two sequences at a time). Every tracks file, every mask and every trajectory in the leader board's
format came out the same bytes as the ones behind the right half of the table, and the last line read 0.448 % / 0.0154 deg/m over
56560 samples. The runs are deterministic and do not depend on the number of threads. Another CPU or compiler
changes the rounding, and the numbers then move a little ([README.md](../../README.md), "Ready-to-run
evaluations"). With the code as it is now `CAUSAL=0` still gives those bytes, and the default the bytes of the
runs of the left half (section 3, "Checked").

## 2. Settings

The estimator's reference configuration (the settings in `run.sh`) is as it was. What follows is added on a UZH-FPV
sequence only, that is on a name with a folder `<data>/uzhfpv/<seq>/mav0`.

**The profile**, `profiles/uzhfpv.env` (new). `run.sh` adds it on every UZH-FPV sequence, as it adds `aria.env` on
LaMAria. The third column is what the estimator has without it. The errors are those of outdoor_forward_1 where
nothing else is said, each step on top of the one before (the table of [uzhfpv.md](uzhfpv.md), section 4).

| setting | profile | without | what it is | why, and what it bought |
|---|---|---|---|---|
| `NA` | 0.03 | 1 | scale on the accelerometer's white-noise density of the tracks file | the dataset's `imu.yaml` gives 0.1 m/s2/sqrt(Hz), 30 times the sensor's; with `NG`: 3.39 % to 0.77 % (flight only) |
| `NG` | 0.004 | 1 | the same for the gyroscope | the file gives 0.05 rad/s/sqrt(Hz), 250 times the sensor's |
| `BAW` | 2e-4 | 8.6e-4 | random walk of the accelerometer bias (m/s2/sqrt(s)) | a looser walk lets the bias follow the errors of the images; with `BGW`, in two steps: 0.624 % to 0.576 %, then 0.563 % to 0.508 % |
| `BGW` | 1e-5 | 2.2e-5 | random walk of the gyroscope bias (rad/s/sqrt(s)) | the same |
| `BA0` | 0.03 | 0.1 | sigma of the first accelerometer bias (m/s2) | the take-off throws a loosely held bias off by 0.15 m/s2 for some seconds; 0.51 % to 0.49 % |
| `BAWZ` | 1e-2 | not set (`BAW`) | random walk of the accelerometer bias along the sensor's z axis (a new setting, section 3) | the vertical bias falls by 0.03 to 0.4 m/s2 in the 10 to 15 s after a take-off; with the next two, all sixteen: 0.534 % to 0.448 %, 0.0201 to 0.0154 deg/m |
| `CAL` | `r0t0r1t1i0i1` | `r0t0r1t1` | the states of the calibration: `i0 i1` adds intrinsics of the two cameras | the principal points on the flights are 1 to 2.5 px from Kalibr's |
| `CALINT` | `2,3` | `all` | which intrinsics: parameters 2 and 3, the principal point (prior 1 px) | with the focal lengths or the distortion free the forward rig gets worse |

**`run.sh`, on a UZH-FPV sequence:** `PHCAL=<data>/uzhfpv/<seq>/kb.txt` (Kalibr's intrinsics of the rig),
`PHDIR=<data>/uzhfpv/<seq>/mav0`, `PHN=350` photometric points (as on TUM-VI), `PHMAXR=330` (the image circle in
px; 230 without), `PHMASK=<work>/tracks/uzhfpv/<seq>_masklive0.txt,<seq>_masklive1.txt` (a new setting, section 3:
the lists of masks as they are known while the recording runs), the tracks file
`<work>/tracks/uzhfpv/<seq>_st.txt`. With `CAUSAL=0`: the two masks of the whole recording, `<seq>_mask0.png`,
`<seq>_mask1.png`, and the tracks `<seq>_batch_st.txt`.
`MASK=0` runs without masks, `PHMASK=<files>` among the arguments takes those; the other data sets get `PHMASK=`
(none) and `BAWZ=-1` (not set) from `run.sh`, so that a value exported in the calling shell does not reach them.

**`tracks.sh`, on a UZH-FPV sequence:** `srif-track mask --live` for each camera, then `srif-track klt --tumvi
--stereo` with TUM-VI's `--mindist 22 --angular 2.5 --anchor 3` and

| option | value | with `CAUSAL=0` | on TUM-VI | why |
|---|---|---|---|---|
| `--xcal-live` | given | `--xcal 200` | (new options) | the second camera's rotation against the first is not the calibrated one: the outdoor forward rig is 5 to 6.5 mrad off, the indoor rigs up to 9 mrad on some days. Live: the tracks file keeps Kalibr's stereo chain and the cross-camera gate follows a fit of the matches seen so far. `--xcal 200`: refitted from 200 images of the recording before the tracking and written into the tracks file; 0.77 % to 0.62 % |
| `--mask` | the two lists of `mask --live` | the two masks of `mask` | (new option) | the drone's frame is in the images (9.6 % of the forward rig's left image outdoors); 0.58 % to 0.56 %. Live: the masks as they are known while the recording runs, each used from its time on, in the tracker and in the estimator (`PHMASK`) |
| `--maxr` | 330 | 330 | 230 | the image circle of this lens on 640 x 480 |
| `--step` | 1 | 1 | 2 | every image is a frame: 30 Hz |
| `--t0` | 1.2 | -4 | -4 | the first frame 1.2 s after the first image, attitude and gyroscope bias from the second before (every recording is at rest then). -4: the quietest second among the first 4 s |
| `--dur` | 1e9 | the time of the landing + 0.5 s | not given | to the end of the recording. `CAUSAL=0`: to the landing found in the inertial samples of the whole recording (`tools/uzhfpv_takeoff.awk`); the tracker counts the duration from its first frame, so the last frame is 0.5 s after the landing plus the 1.1 to 3.4 s of the start |
| `--zero-bg` | not given | not given | given | the first gyroscope bias is the mean rate of the second before the first frame |

The four causal pieces are settings of `tracks.sh` that can also be given one by one: `XLIVE=1` (0: `--xcal`),
`MASK=live` (1: the masks of the whole recording; 0: none), `T0=1.2`, `END=all` (anything else: to the landing;
`DUR=<s>` goes before it). `CAUSAL=0` sets none of them and names the tracks `<seq>_batch_st.txt`; `run.sh
CAUSAL=0` takes those tracks and the two masks. The profile is the same for both.

The settings a tracks file was made with are written next to it (`<seq>..._st.cfg`). `tracks.sh` does not take a
file made with other settings for the ones asked: it says so and ends with exit code 1, and `eval_uzhfpv.sh`
leaves the sequence out. `TRKV=<variant>` names another file.

**Conventions of the conversion and of the scoring** (`get_uzhfpv.sh`, `tools/uzhfpv_submit.awk`):

- image time on the IMU's clock = camera stamp + Kalibr's `timeshift_cam_imu` of the rig (-8.0 and -8.6 ms on the
  outdoor rigs, -16.7 and -14.8 ms indoors);
- a left image and the right image stamped within 1 ms of it are a pair;
- the intrinsics, the extrinsics and the noise file are Kalibr's, as distributed with the rig;
- the score is taken on the trajectory with the stamps of the images as distributed, which is the clock of the
  ground truth (`<out>/<seq>_<tag>.lb.txt`, also the leader board's format).


## 3. Code

Against baseline n.1: 2077 lines added and 29 removed in 21 files of code, scripts and settings (8 of them new), the
unit tests included. The filter's model changed in one place, the process noise of the accelerometer bias
(`BAWZ`). Nothing else of the estimator was touched: the states, the factors, the marginalisation, the solver and
the photometric alignment are as they were.

**The estimator, `srif` (`core/`).**

| file | lines | change |
|---|---|---|
| `core/src/nav.rs` | +33 -2 | `Inertial::ba_walk_z` and `ba_walk_of(axis)`: a walk of its own for the accelerometer bias along the sensor's z axis; `predict` takes it for the process noise; a unit test |
| `core/src/pre/factor.rs` | +1 -1 | the preintegrated factor's `predict` likewise |
| `core/src/io.rs` | +1 | reads `BAWZ` (not set: -1, the axis has `BAW` like the other two) |
| `core/src/photo/mod.rs` | +155 | `Mask` and `Opts::mask`; `photo_setup` reads `PHMASK=<png>[,<png>]`, one 8-bit image per camera, 0 where the camera sees the vehicle, or per camera a list `.txt` of masks with the times from which they hold (`mask_list`); `Photo::mask_at` puts the masks whose time has come in place; a unit test |
| `core/src/photo/track.rs` | +12 -1 | no photometric point is made on the mask, and a point predicted onto it is not followed in that image; the masks of the frame's time; a mask of another size than the images ends the run |
| `core/src/photo/fe_gpu.rs` | +9 -1 | the same test of the prediction in the GPU front end, in both of its prediction paths (written, not compiled: this machine has no CUDA) |

**The tracker, `srif-track` (`track/`).**

| file | lines | change |
|---|---|---|
| `track/src/klt.rs` | +611 -3 | `--xcal <n>`: before the tracking, corners of n images are matched across the two cameras and the small rotation of the second camera that brings them onto their epipolar planes is fitted (Gauss-Newton, Huber at 1 px); it goes into the `E1` line of the tracks file, where the estimator reads the extrinsics. `--xcal-live` (`XLive`, about 160 lines): the same rotation from the matches seen so far, for the gate only. `--xepi <px>`: the epipolar gate of a cross-camera match as an option (1.5 px, as before). `--mask`: no corner on the mask, a track that moves onto it ends, no cross-camera match on the second camera's mask; a list of masks is switched by frame time. Log lines: quartiles of the cross-camera epipolar distance, tracks ended on the vehicle, the live fit. A unit test |
| `track/src/mask.rs` | new, 399 | `srif-track mask`: the vehicle's own pixels, from the edges that stay in place while the scene moves (the gradient of the mean image against the mean gradient, over 300 images), grown by 10 px, with what they cut off from the middle of the image. `mask --live` (`Acc`, `make_live`): the same sums kept image by image in time order, a mask written when 30, 45, 68, ... images with motion are in, and the list of them with their times (`load_list`). Two unit tests |
| `track/src/main.rs` | +43 -3 | the options and the command `mask` |
| `track/src/lib.rs` | +1 | the module |

**The evaluation, `srif-eval` (`eval/`).**

| file | lines | change |
|---|---|---|
| `eval/src/fpv.rs` | new, 411 | `srif-eval fpv`: the leader board's relative error as `rpg_trajectory_evaluation` computes it (checked against that code: the same sample counts and the same numbers at every length). `--pairs` pools sequences over their samples, `--detail` splits by length and into yaw and tilt, `--xyzw` reads the board's format. Five unit tests |
| `eval/src/main.rs` | +5 -1 | the command |

**Scripts and settings.**

| file | lines | change |
|---|---|---|
| `get_uzhfpv.sh` | new, 119 | downloads a sequence and its rig's calibration, checks the archive's member list, unpacks it into a directory of its own, refuses anything there that is not a plain file or a folder, and converts it to the `mav0` layout of TUM-VI: image pairs, times on the IMU's clock, `kb.txt`, the ground truth, `times.txt` with the stamps as distributed |
| `tools/uzhfpv_takeoff.awk` | new, 35 | the end of the rest, the take-off and the landing from the vibration of the motors in the accelerometer |
| `tracks.sh` | +81 -2 | the UZH-FPV case (section 2): masks, tracker, the settings file next to the tracks; `CAUSAL=0`; `XLIVE`, `MASK`, `T0`, `END` one by one; `FLIGHT=1`, `DUR`, `STEP`, `XCAL=0`, `MASK=0` for experiments. Exit code 1 when a UZH-FPV sequence has no tracks as asked (0 otherwise, as before) |
| `run.sh` | +46 -10 | the UZH-FPV case (section 2): the profile, the masks, the trajectory in the board's format, the relative error (`.fpv`) and the ATE (`.sum`) where there is ground truth; `BAWZ=-1 PHMASK=` in the reference configuration |
| `profiles/uzhfpv.env` | new, 27 | the profile (section 2) |
| `tools/uzhfpv_submit.awk` | new, 16 | a trajectory in the leader board's format, each pose with the stamp of its image as distributed |
| `eval_uzhfpv.sh` | new, 32 | download, conversion, tracks, run and score of a sequence or of a set (`outdoor`, `indoor`, `all`, `test`); its `KEY=value` arguments go to `tracks.sh` and to `run.sh` |
| `tools/uzhfpv_pool.sh` | new, 19 | the pooled figure of the existing runs of a tag (`DETAIL=1` per length, `CLOCK=imu` with the estimator's own stamps) |
| `tools/paths.sh` | +21 -5 | the dataset's folders, the test `uzhfpv <seq>`, the sets of sequences |

**Documentation:** `README.md`, `core/README.md` (the profile, `BAWZ`, `PHMASK`, the index list of `CALINT`),
`track/README.md` (`--xcal`, `--xcal-live`, `--xepi`, `mask`), `docs/tried.md` (entries 40 and 41),
`docs/reports/uzhfpv.md` and this page.

**What the other data sets see.** With `BAWZ` not set, `PHMASK` empty and none of `--xcal`, `--xcal-live`, `--mask`
the new code is not reached, with one exception: the log of every `--tumvi --stereo` run of the tracker has one more
line, `cross-camera matching:`, the quartiles of the epipolar distance of the cross-camera matches (the tracks file
is the same bytes). `run.sh` on LaMAria and TUM-VI exports `BAWZ=-1 PHMASK=`, the same as not set.

**Checked** (2026-12-03, with the code as it is here; this machine has no GPU, no VRS library and no LaMAria
recording):

- the unit tests of the four crates pass (85 tests; 10 of them are for the code of this page: the measure,
  the bias walk, the masks of the estimator and of the tracker, the live fit);
- `regress.sh quick`, with the binaries built without the VRS library, gives the stored references exactly on
  everything this machine can run in double precision: the self-tests, `default_room1` (`run.sh` on TUM-VI room1)
  and the five simulations;
- the suite's two single-precision simulations (`sim1_f32`, `simlift1_f32`) differ from their references on this
  machine, and print the same line, character for character, with the binary of n.1: the difference is the
  machine's, not this code's;
- nothing was run on LaMAria, so the suite skips its LaMAria runs and cannot end with `REGRESS PASS` here; the
  change in `fe_gpu.rs` (two tests of a predicted pixel against the mask) was not compiled;
- on UZH-FPV the default tracks file and trajectory, and those of `CAUSAL=0`, are the bytes of the runs of
  section 1 (indoor_45_2, both);
- nothing reaches back: a causal run that stops at the landing (`END=landing`) gives tracks that are the
  first bytes of the tracks of the run that goes on, and the same poses in every digit up to there (indoor_45_12,
  _13; run before the last corrections, which leave the causal tracks and trajectory the same bytes);
- TUM-VI room1 over its full length gave the same tracks file with
  the changed tracker and the same trajectory with the changed estimator, byte for byte (ATE 0.030 m).

## 4. Getting the result again

    git clone <url> srif
    TARGET=vrs srif/build.sh build --release -p srif -p srif-track -p srif-eval
    srif/eval_uzhfpv.sh all                               # the sixteen sequences; prints the figures of section 1
    srif/eval_uzhfpv.sh all CAUSAL=0                      # the preparation from the whole recording: 0.448 % / 0.0154 deg/m
    srif/eval_uzhfpv.sh test                              # the leader board's six: <out>/<seq>_rel.lb.txt, not scored

It needs a Rust toolchain (cargo 1.98 here), `curl`, `unzip`, `awk`; no GPU and no VRS library. The sixteen
archives are 11.9 GB (0.45 to 1.32 GB each) and the converted sequences 11.6 GB, in `<data>/uzhfpv` (`SRIF_DATA`,
default `~/data`). `get_uzhfpv.sh` deletes an archive once it is converted; `srif/get_uzhfpv.sh <seq> KEEP=1`
before the evaluation keeps it in `<data>/uzhfpv/dl`. Tracks and results go to `srif/work` (`SRIF_WORK`). A
sequence that is there is not converted again and its tracks are kept (delete `<work>/tracks/uzhfpv/<seq>_*` to
make them again; a file made with other settings is not taken, section 2); the estimator runs every time.

Other settings are tried without touching the profile: `srif/run.sh <tag> <seq> OBSLOG=/dev/null KEY=value ...`
writes `<out>/<seq>_<tag>.*`, and `srif/tools/uzhfpv_pool.sh <tag> all` gives the figure of that tag. The profile
before the two indoor fixes is `CAL=r0t0r1t1 BAWZ=-1` (0.534 % / 0.0201 deg/m over the sixteen).

The leader board asks that estimates of its six test sequences are not published. `eval_uzhfpv.sh test` leaves them
in the work directory, which git ignores.
