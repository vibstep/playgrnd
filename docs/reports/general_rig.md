# The general rig: N cameras by configuration, one observation-time path (`srif/core_gen`)

2026-11-26. Copy `srif/core_gen` (package `srif-gen`, library `srif`, binary `srif_gen`, target `srif/target/gen`),
made from `srif/core` + the RGB camera of `srif/core_rgb` (its sources of v10, `out/jobs/rg2_src_v10`). Scripts and
logs `out/jobs/gen_*`, status `out/jobs/gen_status.txt`, frozen binaries `out/jobs/gen_bin/`.

Marks: **[meas]** measured here, **[der]** derived, **[read]** my reading of code / documents.

## 1. Conclusions

1. **The cameras are configuration now [read, code].** `srif/core_gen` describes a rig of N cameras (up to 8) by
   `KEY=value` rig files (`RIG=aria | aria_rgb | tumvi | sim_c4 | <path>`) whose keys are environment switches
   (`CAM<k>_*`, any of them overridable per run); without a rig the rig is built from today's switches. Per camera:
   calibration (Fisheye624 or Kannala-Brandt), extrinsics, image stream (SLAM pair, RGB JPEG of the `.vrs`, PNG
   folders), records of an unsynchronized stream, shutter (global / rolling, either row direction), readout, time
   offset, the time model, the window of its observation times, and for each of {extrinsics, intrinsics, time offset,
   readout}: state (prior, walk) or constant. Everything that was "camera 2" or a hard-wired 2 / 3 in the estimator is
   indexed by camera (calibration columns, local columns, `ObsBlks`, `CalVals`, the observation, the log, the
   simulation); in the front end the primary pair stays the pair (`1 - c`) and any number of auxiliary cameras follow
   points into their images and make points on them (core_rgb's RGB logic made per camera).
2. **One observation-time path [der, code].** tau = (stamp_c - stamp_frame) - offset_c + (row/H - 1/2) readout_c
   (+ the parasitic-light term), evaluated through ONE motion table per frame (rs.rs, VI-BA's `RollingShutterData`
   idea) over the union of the cameras' windows. Whether the velocity and time-state Jacobians are used is the
   camera's `CAM<k>_TIME` (`stamp`, `shift` = the rigid small-window form, `pose`, `full`), not its index. Today's two
   timing models are instances: the parasitic-light row time of the SLAM cameras is `shift` + `PLS`, the RGB camera is
   `full` + rolling. A time outside its camera's window is refused (when joining) or makes the residual unusable
   (when a state moves it), counted, never extrapolated.
3. **Nothing changes by default [meas].** With the default switches srif_gen reproduces `build/srif_u6` bit for bit
   (trajectory, observation log, log lines) on R_01_easy (default profile, `PROFILE=none`), sequence_2_11 and
   sequence_3_12 (600 frames) and room1; also when the same configuration is given as `RIG=aria` / `RIG=tumvi`. The
   regression suite (`srif/regress.sh` run on srif-gen, `full`, 46 checks, stored references) passes, every stored
   comparison exact.
4. **core_rgb's RGB run is reproduced [meas]**, observation log and log lines identical, the trajectory identical
   except its last line by 1e-10 m: core_rgb also pushed the RGB observations through the parasitic-light shift at
   time 0, which is a rounding-level non-zero at the last frame of a run (no samples after its stamp); core_gen gives
   that model to its cameras only. With `PLSALL=1` (the old behaviour) the run is bit-identical. The same with
   `RIG=aria_rgb`. core_rgb's simulation (rolling camera, offset and readout as states) is reproduced bit for bit.
5. **Simulation of 3 and 4 cameras with mixed shutters and offsets [meas, 6 seeds]:** consistent (NEES position
   2.0-2.9, attitude 2.6-3.3; with the true times given 2.0-2.4 / 2.8-3.0; ignoring the times 12000-15000), and the
   offsets / readouts are recovered to 0.06-0.22 ms from starts 2-20 ms off, among them a global-shutter camera 20 ms
   late and a rolling shutter read bottom-first; formal sigmas right to a factor 0.6-1.4.
6. **Not general yet (flagged, section 4):** more than two primary cameras (the stereo / x-follow / re-acquisition
   pair logic), cameras 0 and 1 from their own calibration files and in the corner tracker, the GPU paths with more
   than three cameras or timed cameras (refused), lifted points with timed cameras (refused), a time state in the
   `shift` form, per-camera blur weighting (rg2's `RGBBLUR`, not yet adopted, section 7).
7. **Merge [read]:** core_gen can replace both `srif/core` and `srif/core_rgb` (section 7); it also fixes core_rgb's
   cuda build. Not done here (shared files).

## 2. The rig description

### 2.1 Format, and why

A rig is environment: `KEY=value` lines in a rig file, selected with `RIG=<name>` (`srif/core_gen/rigs/<name>.rig`)
or `RIG=<path>`. At the start of `main` every key of the file that the environment does not already hold is put into
the environment (`rig::apply_file`; `#` comments; `$VAR` / `${VAR}` expanded). So:

- a key of the rig and an environment switch are the same thing: any key can be overridden for one run
  (`RIG=aria_rgb CAM2_OFFSET=-2.4`), and a rig file may also carry the estimator's other switches;
- without `RIG` (and without `CAM<k>_*` keys) the rig is **built from today's switches** (`rig::Rig::load`: `PHCAMS`,
  `PHCAL`, `PLS*`, `RGB*`, `SIMRGB*`, `SIMNCAM`, the `CAL` tokens), so every existing configuration is the same
  configuration and computes the same numbers (section 5);
- no new crate (the build is offline): the same syntax as `srif/profiles/*.env`.

TOML would give nesting and types, but would need a parser crate and would separate the rig from the switches that
the profiles and `run.sh` already pass; I chose the flat form [read]. The rig files are in `srif/core_gen/rigs/`, not
in `srif/profiles/` (not mine to change); a merge can move them.

### 2.2 Keys

Per camera k (0 .. `RIG_NCAM`-1, at most `MAXCAM` = 8):

| key | meaning | default (today's switches) |
|---|---|---|
| `CAM<k>_NAME` | label of its log lines | `RGB` for core_rgb's camera, else `CAM<k>` |
| `CAM<k>_CAL` | calibration: `phcal:<line>` (a line of `PHCAL`), or a file with lines `K` (Aria Fisheye624 at full size, 16 numbers) or `B` (Kannala-Brandt fx fy cx cy k0..k3), `E` (camera to body: rotation by rows, position m), `S` (width height [radius] px), `T` (factory time offset, readout, s) | `phcal:0`, `phcal:1`; camera 2: `RGBCAL` |
| `CAM<k>_STREAM` | images: `slam` (cam<k> of `PHDIR` / SLAM stream of `PHVRS`), `vrs:rgb` (the RGB stream of `PHVRS`, JPEG), `png:<dir>` | `slam`; camera 2: `vrs:rgb` |
| `CAM<k>_RECORDS`, `_LEAD`, `_STEP` | a camera not triggered with the frames: its records (`t_ns,exposure_s,gain`), an image goes with the first frame whose stamp is not earlier than its stamp minus LEAD ms; only every STEP-th record | none (triggered); camera 2: `RGBCSV`, `RGBLEAD` 5, `RGBSTEP` 1 |
| `CAM<k>_SHUTTER` | `global` / `rolling` | global; camera 2 rolling |
| `CAM<k>_READOUT` | first row to last (ms; negative: the last row first) | the `T` line, else 5; camera 2 `RGBRO` |
| `CAM<k>_OFFSET` | time offset (ms): the true time of the image is stamp - offset | the `T` line, else 0; camera 2 `RGBTD` |
| `CAM<k>_TIME` | `stamp`, `shift`, `pose`, `full` (section 3) | 0, 1: `shift` with PLS on, else `stamp`; camera 2: `full` (`pose` with `RGBJV=0`) |
| `CAM<k>_TMODEL` | 2 row term, 1 one time per image, 0 image at the frame's stamp | 2; camera 2 `RGBMODEL` |
| `CAM<k>_PLS`, `_EXPO`, `_PLSEPS`, `_PLST0` | the parasitic-light term for a `shift` camera, its exposures | 1 for 0, 1 when PLS is on; `$PHDIR/cam<k>/expo.csv`; `PLSEPS1`, `PLST01` |
| `CAM<k>_WIN` | min,max (ms) of an observation's time against its frame, or `auto` | `shift`: [-`PLSHALFB`, `PLSHALF`] = [-6, 20]; `pose`/`full`: auto (section 3.3) |
| `CAM<k>_STATES` | states among r t i o u (rotation, position, intrinsics, time offset, readout); the rest constants. Appended to `CAL` as tokens `r<k> t<k> i<k> oc<k> ro<k>` | from `CAL` (`tc`, `ro` = camera 2) |
| `CAM<k>_ROTSIG`, `_TRSIG`, `_OFFSIG`, `_ROSIG`, `_OFFRW`, `_RORW` | priors (mrad, mm, ms) and walks (ms / sqrt(s)) | `CALROT`/`CALROT1`/`CALROT2`, `CALTR`/`CALTR2`; 2 ms, 0.5 ms, 1e-3; camera 2 `RGBTDSIG` .. |
| `CAM<k>_CHART` | a point first seen by the camera gets the camera's attitude at the row time as its chart | 1; camera 2 `RGBCHART` |
| `CAM<k>_FE` | `slam` (cameras 0, 1: the primary pair), `aux` (cameras 2 ..), `none` | 0, 1 slam; camera 2 aux with `RGB=1` |
| `CAM<k>_USE N LEV W DEC HOST TRY MAXR THMAX ANCHOR PARTNER` | an auxiliary camera of the front end (core_rgb's `RGBUSE` ..; ANCHOR: the primary camera that must see a point made on it, 0; PARTNER: the other, 1) | core_rgb's values |

Global: `RIG_NCAM` (2 on recordings, 3 with `RGB=1`; 3 in the simulation, `SIMNCAM`), `RIG_NAME`. The rig is printed
(`RIG ...` line) only when it comes from a file or a `CAM<k>_` key, so that the default runs keep their log.

### 2.3 Examples

**Aria (LaMAria), `rigs/aria.rig`** (with `run.sh` + the default profile: today's configuration):

    RIG_NAME=aria
    RIG_NCAM=2
    CAM0_NAME=slam-left
    CAM0_CAL=phcal:0
    CAM0_STREAM=slam
    CAM0_SHUTTER=global
    CAM0_OFFSET=0
    CAM0_TIME=shift          # the parasitic-light row time as a shift of the measurement
    CAM0_PLS=1
    CAM0_WIN=-6,20
    CAM0_STATES=rti
    CAM0_FE=slam
    CAM1_...                 # the same for the right SLAM camera (phcal:1)

**Aria with the RGB camera, `rigs/aria_rgb.rig`**: the two SLAM cameras as above and

    RIG_NCAM=3
    CAM2_NAME=RGB
    CAM2_CAL=$RGBCAL          # K E S T lines (out/jobs/rg_cal/<seq>_rgb_cal.txt)
    CAM2_STREAM=vrs:rgb
    CAM2_RECORDS=$RGBCSV      # t_ns,exposure,gain of the stream (out/jobs/rg_data/<seq>_rgb.csv)
    CAM2_SHUTTER=rolling
    CAM2_READOUT=5
    CAM2_OFFSET=-2.5
    CAM2_TIME=full
    CAM2_WIN=auto
    CAM2_STATES=rti           # add o u for the time offset and the readout as states
    CAM2_ROTSIG=5
    CAM2_TRSIG=1
    CAM2_FE=aux
    CAM2_USE=3
    CAM2_LEV=1
    CAM2_HOST=0
    CAM2_ANCHOR=0
    CAM2_PARTNER=1

**TUM-VI, `rigs/tumvi.rig`**: two Kannala-Brandt global-shutter cameras synchronized with the IMU:

    RIG_NAME=tumvi
    RIG_NCAM=2
    CAM0_CAL=phcal:0
    CAM0_SHUTTER=global
    CAM0_OFFSET=0
    CAM0_TIME=stamp
    CAM0_STATES=rt
    CAM0_FE=slam
    CAM1_...                 # the same (phcal:1)

**A four-camera simulated rig, `rigs/sim_c4.rig`** (section 6): camera 1 a global shutter 20 ms late, camera 2
rolling 50 ms out of phase, camera 3 rolling with the bottom row first, their offsets / readouts as states.

## 3. The observation-time path (`src/timing.rs`)

### 3.1 The time of an observation

Every observation's time against its filter frame's stamp is [der, `Timing::tau`]

    tau = (stamp_c - stamp_frame) - offset_c + (row / H - 1/2) x readout_c   (+ the parasitic-light term)

- `stamp_c - stamp_frame` (`CamT::dt[fid]`) is data: 0 for a camera triggered with the frames; for a stream of its own
  the stamp of the record that goes with the frame (`CAM<k>_RECORDS`; core_rgb's rule: the latest record not later
  than the frame's stamp + LEAD, later than the previous frame's).
- `offset_c` (t_true = stamp - offset, `report/exposure.md` 15.1) and `readout_c` are constants (configured /
  factory `T` line) or states (columns `oc<k>`, `ro<k>`; values `CalVals::rs[k]`, references `CalX::rs_ref[k]`).
- the row term only for `SHUTTER=rolling` (and `TMODEL=2`); rows read last-first with a negative readout.
- the parasitic-light term (pls.rs: `PLS x D(row, exposure) + PLSTD`) for a global-shutter camera in `shift` form.

### 3.2 ONE motion table per frame

`Win::frame_tab(fid, x)` integrates the inertial samples (current biases; IMU matrices when they are states)
backwards and forwards from the frame's stamp over the UNION of the cameras' windows (`Timing::segments`, built once
from the tracks file's packets, reaching across packets) - `rs.rs RsTab`, the idea of VI-BA's `RollingShutterData`.
It is the only integration of this kind: the moved-pose cameras read it from a cache (`Timing::tab`, rebuilt before
every solve and every slide, and for a new frame at its predicted state), pls.rs and the front end build it with the
same function where they need it at another state. A table over a wider window gives the same numbers where a
narrower one is defined (the integration starts at the stamp; unit test `union_window_is_transparent`), which is why
adding the RGB camera's 60 ms window does not change what the parasitic-light model computes.

### 3.3 Four ways an observation's time enters (`CAM<k>_TIME`)

| mode | what it is | columns | today's instance |
|---|---|---|---|
| `stamp` | taken at the frame's stamp (no time model) | standard | cameras without PLS; TUM-VI |
| `shift` | the 'rigid' small-window form: the measurement is shifted by the displacement over tau (`Ob::z -= c`), refreshed before every solve and slide | none on velocity / time | the parasitic-light row time of the SLAM cameras (PLS); `PLSRS` (a rolling shutter of a few ms) |
| `pose` | the residual AT THE MOVED POSE: frame position p + v tau + g tau^2/2, camera rotation Rm Rc, camera position Pm + Rm tc | pose, extrinsics, time states | core_rgb with `RGBJV=0` |
| `full` | `pose` + the columns on the frame's velocity (tau x the position columns; the frame's velocity becomes a local column of the points, 9 per frame) | + velocity | the RGB camera (tau up to 50 ms) |

`shift` is kept as a mode of its own because it is what the PLS model is (its D depends on the image speed and, with
`PLSINT=2`, it is a displacement along the ghost's path, not a single time) and it reproduces today's numbers; at a
few ms the dropped terms are below 0.02 px (`report/rgb_camera.md` 3.1 [der]). The choice of the Jacobians is a key of
the camera, not a camera index: `pose` and `full` differ only in the velocity columns.

Jacobians of the moved-pose observation [der, unit tests `timing::tests`]: point, frame position, attitude, velocity,
host pose, camera rotation, camera position (through the moved body: -rho Pi Rc'), tau (the image velocity
Pi Rc' (-w x y - rho v_b)); time offset = minus that, readout = (row fraction) x that, the measurement -w I (what the
intrinsics states act through, as for every camera). Not in the Jacobians: the biases over tau (through the table,
bounded by `bias_terms_are_small`).

### 3.4 The window

Per camera a window [min, max] of tau (`CAM<k>_WIN`; auto as VI-BA (`InitCalibration.cpp`, `initRollingShutterData`:
readout + slack + 2 (|offset| + slack)): the camera's stamp offsets over the recording widened by |readout|/2 (rolling)
+ |offset| + 5 ms (simulation: 15 ms); `shift` cameras [-`PLSHALFB`, `PLSHALF`]). The table covers the union.
- an observation whose tau is outside its camera's window is **refused when it joins its frame** (`Win::tm_join`,
  counted per camera; one line `TIMING: ...` at the end of the run when anything was refused);
- a time state that moves a tau out of the window makes that residual unusable (None, as for a point behind the
  camera; counted `left`) - never an extrapolation of the table;
- inside the window, at the ends of a recording the samples may not reach (the first frame has none before its
  stamp, the last none after): the table holds the end sample as before, and every such evaluation is counted
  (`beyond`). VI-BA throws in both cases [read].

### 3.5 The two instances of today

- **PLS** (parasitic light, `pls.rs`): cameras with `TIME=shift` and `PLS=1` (by default 0 and 1 when a PLS switch is
  set). Its table is `frame_tab` (the union window holds its [-6, 20] ms); per camera eps, t0, exposures
  (`CAM<k>_PLSEPS`, `_PLST0`, `_EXPO`). The shift is applied only to the cameras of the model (core / core_rgb shifted
  every observation, at time PLSTD for a camera without exposures: see 5.2 for the one consequence; `PLSALL=1` gives
  the old behaviour).
- **RGB** (core_rgb's `rsc.rs`, now `timing.rs`): camera 2 `TIME=full`, rolling, records of its stream, offset
  -2.5 ms, readout 5 ms. Every `if camera == 2` of the estimator became a property of the camera (`Timing::is`,
  `CamT::jv`, `CamT::col`, `CamT::chart`), every RGB branch of the front end a property of an auxiliary camera.

### 3.6 Where in the code

New: `src/rig.rs` (rig files, `CAM<k>_*` keys, `Rig::load` with the legacy mapping, token helpers), `src/timing.rs`
(replaces `rsc.rs`: `Timing` / `CamT` per camera, `frame_tab`, `rs_eff`, `obs_res_rs`, `rs_time_cols`, `tm_join`,
`setup`, `setup_sim`, `replay_model`, tests), `rigs/*.rig`. Changed: `lib.rs` (`MAXCAM`), `points.rs` (arrays,
`Win::tm`), `calx.rs` (per-camera intrinsics and time states, tokens `oc<k> ro<k>`), `cal.rs` (extrinsics of every
camera, `CAM<k>_ROTSIG/TRSIG`), `linearize.rs` (`CamFrames` per rig camera, local velocity columns from
`jv_any`), `slide.rs`, `optimize.rs` (join check, tables, chart), `pls.rs` (per camera, on `frame_tab`, `PLSALL`),
`main.rs` (rig file, rig, `STATES` to `CAL`), `sim.rs` (`SIMNCAM`, per-camera truth), `io.rs` (`load_rig`),
`latents.rs`, `hist.rs`, `histsim.rs` (arrays), `photo/mod.rs`, `photo/track.rs`, `photo/img.rs` (auxiliary
cameras), `photo/fe_gpu.rs` (core_rgb's cuda build fix).

## 4. What is configurable, and what is not yet

**Configurable now** [read, code]:

- the number of cameras (1 .. 8; `MAXCAM` is a compile-time bound of fixed arrays, `[M3; MAXCAM]` where there were
  `[M3; 3]`: unused entries are identity / column -1 and cost nothing; raising it is one constant);
- per camera: calibration source (Aria Fisheye624 or Kannala-Brandt), extrinsics (tracks file for 0, 1; the
  calibration file's `E` line for 2 ..), shutter, readout (sign = direction), time offset, its stream's records (any
  stamp offset against the frames, any rate below the frames'), the time model (`stamp | shift | pose | full`, the
  velocity columns being the difference of the last two), the window, and for each of {extrinsics rotation, position,
  intrinsics, time offset, readout}: state (prior sigma, walk) or constant;
- the front end: cameras 0, 1 as the primary pair (as today: `PHCAMS`, `PHSTEREO`, `PHXFOLLOW`), any number of
  auxiliary cameras 2 .. (each its stream `vrs:rgb` or `png:<dir>`, its records or triggered with the frames, its
  model, its time view with or without a time model, follow / make roles, anchor and partner among 0, 1, its weight,
  level, budget);
- the observation log: the same lines (`frame id camera px py kind`) for any camera index (pixels of the full-size
  image of an auxiliary camera, as core_rgb wrote camera 2); replay (`srif_gen real <tracks> <log>`) reads every
  camera of the rig (`io::load_rig`; an auxiliary camera's model from its calibration file, its weight as in the front
  end);
- the simulation: `SIMNCAM` cameras (up to 8 orientations), each with its true stamp offset / time offset / readout /
  shutter (`SIMCAM<k>_DT TD RO ROLL`).

**Not yet** (flagged):

1. **More than two primary cameras.** The stereo search at creation, x-follow, re-acquisition and the realignment are
   written for the pair (`1 - c`); a third primary camera (e.g. a four-camera headset with two pairs) would need the
   pair logic replaced by a partner list. The auxiliary-camera path covers extra cameras that follow / make points
   with an anchor in the pair.
2. **Cameras 0 and 1 from a calibration file of their own**: their models come from `PHCAL` and their extrinsics from
   the tracks file (`CAM0_CAL` other than `phcal:0` is read for the time model only). Corner tracks (`srif/track`) know
   two cameras.
3. **GPU**: the device kernels hold three cameras and no moved-pose observation: `GPU=1` is refused with more than
   three cameras, with a `pose` / `full` camera or with an auxiliary camera of the front end (as core_rgb refused RGB).
4. **Lifted points** (`LIFT`) refuse moved-pose cameras (as core_rgb).
5. **A shift-mode time state**: a time offset / readout as a state needs `pose` or `full` (refused otherwise): the
   shift form has no time columns.
6. **Two moved-pose cameras in one stereo search** (aux to aux): the anchor / partner of an auxiliary camera must be
   0 or 1.
7. The **parasitic-light term in `pose` / `full`** (a moved-pose camera whose time also has the PLS term) is not
   offered: PLS stays a `shift`.
8. **Per-camera noise / blur weighting**: an auxiliary camera has a constant weight factor (`CAM<k>_W`); core_rgb v11's
   `RGBBLUR` (the rg2 agent's) is not ported (section 7).
9. The **calibration file format** for auxiliary cameras is core_rgb's (`K E S T`, plus `B` for Kannala-Brandt); no
   reader of the `.vrs` calibration (core_rgb's `rg_cal.py` writes it).

## 5. Verification

### 5.1 Against today's binaries (task 4a, 4b) [meas]

`out/jobs/gen_bit.sh` (after `sw_bit.sh`): the reference binary and srif_gen one after the other through
`srif/run.sh` (2 threads each, default profile unless said); compared: trajectory without the wall-time column,
observation log, log lines without times (lines with times, and srif_gen's `RIG` lines, dropped). Lines in
`out/jobs/gen_bit.out` (binaries i1 .. i5 of the work; the final one is `gen_bin/i5`), runs by `gen_chk.sh`.

| run | reference | trajectory | observation log | log lines |
|---|---|---|---|---|
| R_01_easy 300, default profile | build/srif_u6 | same | same (6.7 MB) | same (29) |
| R_01_easy 300, `PROFILE=none` | srif_u6 | same | same | same (14) |
| R_01_easy 300, `RIG=aria` | srif_u6 | same | same | same |
| sequence_2_11 600, default | srif_u6 | same | same (13.7 MB) | same (30) |
| sequence_3_12 600, default (its start needs rule 2) | srif_u6 | same | same (12.5 MB) | same (64) |
| room1 300 (TUM-VI, no profile) | srif_u6 | same | same (6.8 MB) | same (13) |
| room1 300, `RIG=tumvi` | srif_u6 | same | same | same |
| sequence_2_11 600, core_rgb's RGB run (`RGB=1 RGBTD=-2.5 CAL+=r2t2i2`, profile) | rg_bin/v10 | same but the LAST line (1e-10 m) | same (25.1 MB) | same (39; the RGB decoding time masked) |
| the same, `RIG=aria_rgb` | rg_bin/v10 | same but the last line (1e-10 m) | same | same |
| the same, `PLSALL=1` | rg_bin/v10 | **same** | same | same |

All ten rows were run again on the final binary `gen_bin/i5` with the same verdicts (lines `[i5]` of `gen_bit.out`); the rows R_01_easy default and the RGB run also on i1 .. i4.

### 5.2 The one difference with core_rgb, explained [meas + der]

core / core_rgb give every observation of a frame an entry of the parasitic-light model (pls.rs `pls_new`,
`pls_refresh`), including core_rgb's RGB observations: their exposure is unknown, so their time is PLSTD = 0 and the
shift is the displacement of the motion table over 0 s. That is exactly zero where the table has a boundary at the
stamp (samples after it), but the LAST frame of a run has no samples after its stamp: the table's last interval ends
before the stamp and the evaluation at 0 steps 1 ms forward from it with the held sample (Rm = Exp(w d) Exp(-w d)
rounded), a shift of rounding size. core_gen gives the model to its cameras only (`CAM<k>_PLS`), so the RGB
observations keep their measurement. Consequence: the trajectory's last line differs at 1e-10 m, everything before it,
the observation log and the log lines are identical. `PLSALL=1` (compatibility switch: every camera through the PLS
evaluation, as before) makes the run bit-identical, which confirms the cause.

### 5.3 Unit tests (task 4c) [meas]

`cargo test --release -p srif-gen --features vrs --lib`: **41 pass** (core_rgb: 39; `rsc::tests` replaced by
`timing::tests` (4) and `rig::tests` (1)); f32: 37 pass; doc tests pass. `timing::tests`:

- `general_jacobians` (24 cases: cameras 2, 3, 6; rolling and global shutter; out of phase (-50.1 ms), in phase
  (+0.4 ms), triggered with the frame; hosted or not; fisheye on / off; 12 cases with the row near an end of the image
  and the window ending 0.01 ms beyond the observation's time): every column against central differences: point (3),
  position, attitude, velocity (9), host pose (6), camera rotation (3), camera position (3), the measurement (2: what
  the intrinsics act through), time offset, readout (absent for a global shutter, checked). And the window: a time
  offset moved 0.1 ms out makes the residual unusable and is counted; joining is accepted inside and refused outside.
- `residual_is_at_the_moved_pose` (12 cases): an observation exact for the explicitly moved body has a zero residual
  (cameras 2 and 5, rolling / global, three phases); a global shutter's time does not depend on the row.
- `bias_terms_are_small`: the bias terms left out of the Jacobians are within their bound at 50 ms.
- `union_window_is_transparent`: a table over a wider window gives the same bits where the narrower is defined.
- `rig::tests::tokens`: the CAL tokens (`oc<k>`, `ro<k>`, core_rgb's `tc`, `ro`) and the `$VAR` expansion.

### 5.4 Builds and the regression suite (task 4e) [meas]

- double, f32 (`--features f32,vrs`), cuda (`--features cuda,vrs`, CUDA 13.5): compile without warnings; cuda + f32
  compiles (the regression suite's build; its warnings not inspected).
  core_rgb v10's cuda build did NOT compile (two `Nc` literals in `photo/fe_gpu.rs` without its new field `so2`);
  fixed here.
- `out/jobs/gen_regress.sh full` (= `srif/regress.sh` on srif-gen, written by `gen_mkregress.py`: same checks, same
  stored references `srif/regress/*.ref`, its own build and output directories; 2 threads): **REGRESS PASS (46
  checks, mode full)**, every stored comparison exact (`out/jobs/gen_regress_full.out`). The first `quick` run failed
  its two estimator unit-test checks on a doc test (a formula in `timing.rs`'s module comment taken as Rust); fixed
  before the full run. On the final sources (with the observation-log writer fix of 5.5) `quick` again: REGRESS PASS (38 checks)
  (`out/jobs/gen_regress_quick2.out`).

### 5.5 Observation-log replay of three cameras [meas]

`out/jobs/gen_replay.sh`: core_rgb's RGB run's observation log (v10, 600 frames, 182986 RGB lines among the SLAM
ones) replayed by srif_gen without the front end (`PHOTO=0`, the same rig): runs to the end, 176708 RGB observations
used at their row times (tau -49.95 .. -45.20 ms; the rest gated / gone, none refused), ATE 0.114 m
(`out/jobs/gen_replay.out`). (It found a crash of the observation-log writer when the front end is off and a camera
2 .. has observations; fixed in i5.)

## 6. Simulation: three and four cameras, mixed shutters and offsets

`out/jobs/gen_sim.sh gen_simA.list` (binary i4: the final `gen_bin/i5` without the observation-log writer fix of 5.5, which the simulation does not use; i4 itself deleted), output `out/jobs/gen_simA.out`, per run
`out/jobs/gen_sim/gen_simA/`. The base of core_rgb's simulations (`report/rgb_camera.md` 5): 300 frames at 10 Hz,
150 points, noise 0.3 px, body rate 0.78 rad/s rms, speed 2.9 m/s rms, near points, 6 seeds; rms error over the
seeds, mean NEES (3 if consistent). Truth per camera `SIMCAM<k>_DT TD RO ROLL`; camera k's points are tracks k mod n
(the simulated cameras share no point, so every point is hosted in its own camera: the moved-pose host case).

Rigs: **A** core_rgb's D3 "rec_out" (camera 2 rolling, readout 7 ms, offset 3 ms, 50 ms out of phase; states from
0 and 5 ms). **B (3 cameras)**: camera 0 global at the stamp; camera 1 global, its images 20 ms older than their
stamps (offset 20 ms, state from 0, prior 30 ms, window -45 .. 15 ms); camera 2 as in A. **C (4 cameras)**: B + camera
3 (backwards) rolling with the LAST row read first (readout -10 ms, state from -8 ms), offset -4 ms (state from 0),
in phase. "true": the filter given the true values as constants; "ignored": the same truth, the filter's cameras at
`stamp`; "gs": all four global at the stamp (no time effects at all).

| rig | position (m) | attitude (mrad) | NEES position / attitude |
|---|---|---|---|
| A, core_rgb's switches (`SIMRGB=1 ... CAL=tcro`) | 0.0239 | 0.706 | 2.02 / 2.66 |
| A, the general keys (`SIMCAM2_* CAM2_TIME=full CAM2_STATES=ou`) | 0.0239 | 0.706 | 2.02 / 2.66 |
| B, offsets / readout as states, `full` | 0.0290 | 0.820 | 2.83 / 3.10 |
| B, the same with `pose` (no velocity columns) | 0.0303 | 0.825 | 2.92 / 3.11 |
| B, true values as constants | 0.0264 | 0.734 | 2.42 / 2.84 |
| B, times ignored | 0.787 | 31.1 | 14500 / 13300 |
| C, offsets / readouts as states, `full` | 0.0228 | 0.689 | 2.04 / 3.25 |
| C, true values as constants | 0.0231 | 0.651 | 2.01 / 2.99 |
| C, all global at the stamp (reference) | 0.0208 | 0.590 | 1.88 / 2.64 |
| C, times ignored | 1.31 | 29.7 | 11900 / 12900 |

Recovery of the time states (mean estimate over 6 seeds, rms error, mean formal sigma, rms of error / sigma):

| rig, state | truth | estimate | rms error | sigma | rms error / sigma |
|---|---|---|---|---|---|
| A tc = oc2 (time offset, camera 2) | 3 ms | 3.056 ms | 0.083 ms | 0.085 ms | 0.98 |
| A ro = ro2 (readout) | 7 ms | 7.035 ms | 0.099 ms | 0.175 ms | 0.58 |
| B oc1 (global camera, 20 ms late) | 20 ms | 20.021 ms | 0.063 ms | 0.080 ms | 0.79 |
| B oc2 | 3 ms | 3.016 ms | 0.066 ms | 0.087 ms | 0.76 |
| B ro2 | 7 ms | 6.969 ms | 0.128 ms | 0.177 ms | 0.72 |
| C oc1 | 20 ms | 19.982 ms | 0.104 ms | 0.074 ms | 1.40 |
| C oc2 | 3 ms | 2.960 ms | 0.105 ms | 0.084 ms | 1.23 |
| C ro2 | 7 ms | 6.971 ms | 0.218 ms | 0.184 ms | 1.18 |
| C oc3 (bottom row first) | -4 ms | -4.008 ms | 0.080 ms | 0.081 ms | 0.99 |
| C ro3 | -10 ms | -9.915 ms | 0.202 ms | 0.187 ms | 1.11 |

[meas]
- **A is core_rgb's simulation, bit for bit**: the six seeds of `rgb_leg` give the same result lines as core_rgb's
  `rg_sim/rg_simD3/rec_out_*` (times dropped), and `rgb_gen` (the same rig in the general keys) the same as
  `rgb_leg` up to the states' names (`gen_simcmp.sh`).
- **Consistent with 3 and 4 cameras and mixed shutters / offsets**: NEES 2.0-2.9 (position) and 2.6-3.3 (attitude)
  with the time states open, as with the true values given (2.0-2.4 / 2.8-3.0) and the all-global reference
  (1.9 / 2.6). Ignoring the times (the filter at the stamp) is inconsistent by four orders of magnitude.
- **The offsets and readouts are recovered** to 0.06-0.22 ms from starts 2-20 ms off, including a global-shutter
  camera 20 ms late and a rolling shutter read bottom-first (negative readout). The formal sigmas are right to a
  factor 0.6-1.4 over 6 seeds (in C the three time offsets are 1.2-1.4 x optimistic; with 6 seeds the rms of
  error / sigma has a sampling spread of about +-0.3 [der]).
- `pose` against `full` (B): the velocity columns change the position error by 4 % (0.0303 -> 0.0290 m) at
  tau up to 53 ms; core_rgb found the same order (0.024 -> 0.023 m, report/rgb_camera.md 5).
- **The window at work**: in B one seed (5, both `full` and `pose`) had 500 residuals refused because a time state
  moved a time out of its camera's window during the run (a line `TIMING:`; I did not identify which camera: the
  counter is not per camera; its results are in the table and look like the other seeds'). In C every seed counts
  1900-2900 evaluations beyond the inertial samples: camera 3's observations of the first frame, whose filter time
  (from the starting readout) falls before the first frame's stamp, where the simulation has no samples (the truth
  refuses such observations; the filter holds the end sample and counts it).
- `rigs/sim_c4.rig` (rig C as a file, `gen_simB.list`): the six seeds give the same result lines as `c4_mix` given by environment keys [meas].

## 7. Merging core_gen into core

core_gen is meant to **replace both `srif/core` and `srif/core_rgb`**: with today's switches it computes what
`build/srif_u6` (= core) computes, with core_rgb's switches what `rg_bin/v10` computes (one rounding-level difference
at the last frame of a run, 5.2; identical with `PLSALL=1`). Nothing in `srif/track`, `srif/vrs`, `srif/models`,
`srif/run.sh` or the profiles has to change for it.

Steps (none done: they change shared files):

1. **rg2's switches of core_rgb v11** (`out/jobs/rg2_status.txt`; not adopted at the time of writing):
   - `RGBSTEP` is already here: it is `CAM<k>_STEP` of any camera with records (same rule `index % k == 0`; with
     `RGB=1` the legacy name `RGBSTEP` is read for camera 2, and its log line kept).
   - `RGBBLUR` (weight x s0 / sqrt(s0^2 + RGBBLUR b^2 / 12), b = exposure x image speed at the row time): goes to
     `photo/track.rs` where an auxiliary camera's weight is set (`View::obs`, `stereo_init_c`, the new-point
     observation: `o.w * o.aux[c].w`), as `CAM<k>_BLUR`; the exposure per frame is `Timing::c[k].te` and the image
     speed the moved-pose observation's `jt` (as rg2 computes it). About 30 lines.
   - `RGBDIAG` (residuals by blur class): a per-camera statistic in `Brk::rs_count` / `rs_done` (`timing.rs`). About
     40 lines.
   Port them when the rg2 agent's results adopt them, with their bit checks against `rg_bin/v11` (switches off: v10;
   the same last-frame difference).
2. Rename the package `srif-gen` -> `srif`, binary `srif_gen` -> `srif` (Cargo.toml of the crate), move `core_gen` to
   `core`, delete `core_rgb` (its README section stays as the RGB camera's documentation; `rsc.rs` is `timing.rs`).
3. `srif/regress.sh` needs no change after the rename (`out/jobs/gen_regress.sh` is regress.sh on srif-gen; it passed
   quick and full with the stored references, section 5). Freeze the binary as `build/srif_u7`.
4. Optional: move `rigs/` next to `srif/profiles/` and let `run_profile.sh` pass `RIG=aria` on LaMAria and
   `RIG=tumvi` on TUM-VI (no number changes: 5.1).
5. The cuda build of core_rgb v10 did not compile (`photo/fe_gpu.rs`: two `Nc` literals without core_rgb's new field
   `so2`) [meas]; fixed here (`so2: None`).
