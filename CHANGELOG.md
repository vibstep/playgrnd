# Changelog

The baselines of the estimator, newest first. A baseline is a state of the estimator and of its Aria profile
(`profiles/aria.env`) with which full-length runs on LaMAria were made. Switches called "off" are in the binary but
not in a profile. Every switch: [core/README.md](core/README.md); design: [docs/DESIGN.md](docs/DESIGN.md).

## 6.2 (2026-12-25)

The filter of n.5 with the RGB camera, a fix for starts at rest and ties across a revisit, the last from a SIFT tracker
in Rust that runs inside the filter. `run.sh` on a LaMAria recording runs it by default. New beside the filter: scripts
for more data sets and a viewer. (n.6 and 6.1, named in docs/tried.md, were internal steps from n.5 to 6.2.)

Profile (`aria`; the profile of n.5 is kept as `aria_v3`)
- RGB camera on: `RGB=1 RGBUSE=3 RGBTRY=100 RGBTD=-2.5 RGBRO=5 VRS=1`, its extrinsics and focal length as states
  (`r2t2i2` appended to `CAL`). At night: `RGBTEMAX=15` with `RGBBLURP=1.5 RGBBLURTE=10` (in images exposed longer than
  10 ms a point is aligned only when its predicted motion blur is at most 1.5 px) and `GATEAUX=1 GATEAUXTE=10` (a failed
  RGB row there is removed alone when a row of the grey cameras passed).
- `RESTPH=1`: no photometric points after a start at rest until the device moves.
- `PLACE=2 LIVESIFT=1 OSIG=1.45 GAPMAX=30000`: ties across a revisit; `PLACEINTR=1 PLACEPLS=1`: the pixels of their
  place rigs.
- `SEMDELAY=3`: label maps, where given, act 3 frames per map late; `SRIF_SEMDELAY` or `SEMDELAY` override it.
- New keys of `run_profile.sh`: `RP_NEEDS_VRS` (keys dropped without a `.vrs` recording or with `VRS=0`) and
  `RP_VRS_CAL` (calibration tokens added with the RGB camera). A recording without `.vrs` runs without RGB, one
  without label maps with the elevation sky rule, as before. TUM-VI is unchanged.
- `run.sh`: `LIVESIFTTHREADS` (default 3); the virtual-memory cap `MEMCAP` is 12000 MB when the tracker runs inside.

Ties across a revisit
- `PLACE=1|2` (`place.rs`): a place frame becomes a historical keyrig that holds its pixels (6 dense columns); a later
  observation that matches a pixel of a standing rig at least 30 s older makes a point hosted in that rig. At most 32
  rigs stand. Strictly causal: nothing is known about a feature's return before it returns.
- `PLACEINTR=1`, `PLACEPLS=1` (off in the binary, on in the profile): the pixel a place rig holds is moved to the
  estimated intrinsics and gets the parasitic-light shift of its frame, as the same point's observations in the frames
  do. Without them a run of ties from one camera to the other turned the heading (docs/tried.md item 65).
- `LIVESIFT=1` (`livesift.rs`, new crate `sift/`): extractor, matcher with a five-point consensus, and the tracker that
  names place frames and finds revisits, on its own threads beside the filter, with the filter's own poses. The result
  does not depend on the number of threads or on timing. `srif-sift track` runs the tracker alone on a recording.
- Options that stay off: `LIVESIFTOPT=thin=1,...` (which rigs stand decided on a fixed clock), `candang`, `ncandold`
  (older revisit candidates), `PLACEWAIT`; on the four training recordings compared with four samples each no option
  is better in the mean (docs/tried.md item 64). `HOLD=1` (`hold.rs`): points held dormant across a gap; dropped.

Estimator (off unless said)
- RGB blur gates `RGBBLURF` (per image), `RGBBLURP` (per point), `RGBBLURLOG`; `GATEAUX` (both on in part, above).
- `TRKPTSWINRUN`: a window of its own for the point-count rule mid-run. `VIAHAND`: after a loss
  mid-run the last kept state is handed to the starts that follow.
- `CALROTRW<k>` (random walk of a camera's rotation), `PLSGDX<c>`, `PLSGDY<c>`, `PLSGDREF<c>`, `PLSGDK<c>` (a
  displacement of the parasitic-light ghost), `PHSATMASK` (saturated samples left out of the alignment), `PHHP`
  (high-passed images), `PHID0` (replays of an observation log): experimental.
- `RTSSTEP=1`: a cheaper record for the backward smoother.
- `CPUS=<list>`, `LIVESIFTCPUS=<list>`: processors of the threads. Scheduling only.
- Logs for a batch adjustment on the filter's model: `INGLOG8`, more columns of `OBSLOG` and `OBSUSE`, `srif
  evalmodel` (the filter's cost terms at a stored state).
- Speed: two rounds with bit-identical output (docs/tried.md item 63).
- Features whose ray is not finite or far outside the camera model are left out before matching.

- `PHTEPI`, `PHTEPIU` (a point with uncertain depth is observed only near its epipolar segment, the width from the
  uncertainty of the predicted pose) and `PHEPI` (the other camera's observation on the epipolar curve): docs/tried.md
  item 66.
- `BAWZ` (a walk of its own for the accelerometer bias along the sensor's z axis), `PHMASK` (the vehicle's own pixels
  in the images), `PHRADTAN=1` (pinhole cameras with radial-tangential distortion), `VERGCOV`, `W1`: set by the scripts
  and profiles of the data sets below, or for analysis.

Data sets (scripts at the top of the folder; README.md, "Data sets")
- EuRoC (`get_euroc.sh`) and any recording in its layout; KITTI raw drives (`get_kitti.sh`), a first trial.
- UZH-FPV drone racing: `get_uzhfpv.sh`, `eval_uzhfpv.sh`, `profiles/uzhfpv.env`, `srif-eval fpv` (relative error as
  rpg_trajectory_evaluation computes it). In the tracker: a stereo self-calibration (`--xcal`, `--xcal-live`) and masks
  of the vehicle (`srif-track mask`, `--mask`). Report: docs/reports/uzhfpv.md.
- FGI Masala, a drone 40 to 100 m above the ground: `get_masala.sh`, `eval_masala.sh`, `tools/masala_convert.py`,
  `tools/flight_td.py`, `srif-eval ate --gap`. Report: docs/reports/uzhfpv_flight_summary.md.
- `tools/rig_convert.py`: unpacked recordings of Monado SLAM, TUM rolling shutter, GrandTour and 4Seasons in the layout
  of a flight recording; `MASK=1` in a recording's `flight.env` masks the vehicle's own parts (`tracks.sh`, `run.sh`).
- The analyses behind the settings of UZH-FPV and Masala, with their scripts: docs/reports/drone_analysis.md.

Viewer (new crate `viz/`, program `srif-viz`)
- `run.sh <tag> <seq> VIZ=1` (or `VIZREC=<file>`) writes a record of the run, `view.sh <tag> <seq>` serves it to a
  browser on this machine, during the run or afterwards: images with the points and their use, the point cloud, the
  trajectory, the window and the place rigs. The estimate is the same bit for bit with and without the record.

Bridge (`srif bridge`, off by default)
- `BRGGPS=<file>`: a relative position-and-heading prior from GPS fixes on both sides of a gap; `BRGBGSD`: the
  gyroscope biases of the ends as estimates. `BRGBAROV`, `BRGENDV`: ends on a vehicle.

Tests and docs
- `regress.sh`: `default_aria` regenerated for the new default; new check `default_v3` (`PROFILE=aria_v3`) with n.5's
  reference; the unit tests of `sift/` and `viz/`; references hold no path. The other references are those of n.5.
- docs/tried.md items 49 to 66, docs/DESIGN.md, core/README.md, sift/README.md.

## n.5 (2026-12-09)

The filter of n.4 with one more restart rule in the Aria profile, one way of smoothing, and a bridge that checks
itself.

Profile and estimator
- New restart rule `BAJUMP=d`, the jump of the accelerometer bias; the Aria profile sets `BAJUMP=0.12`. At a
  trajectory line later than `BAJSTART` (60 s) after the filter's start, an alarm when the line's accelerometer bias
  lies more than d m/s^2 from the per-axis median of the segment's lines from `BAJWIN` (12 s) to `BAJLAG` (2 s)
  before it. The segment then ends `BAJBACK` (1 s) before the last line with a distance below `BAJLO` (0.05),
  looked for within `BAJLOOK` (10 s), and the run restarts as after a loss of tracking mid-run. For a filter that
  follows the inside of a moving vehicle and takes the vehicle's acceleration into the bias while tracking looks
  healthy; it looks neither at the speed nor at the points. Tested after `VIASN`, `DIVV`, `TRKLOST`, `TRKPTS`; in the
  segment file such a segment ends `lost` with `lost_by` = `bias`.
- `srif smooth` has one way of smoothing: the calibration is smoothed backward with its walk, and a calibration
  state under the safe start's hold or opening is carried back unchanged through that phase (the former
  `RTSCAL=2`). The switch `RTSCAL` and its other modes are removed.

Bridge (`srif bridge`)
- Barometer: `BRGBARO=<file>` (written by `srif-vrs dump-baro`). The barometric height change between the two ends
  of a bridge tests every bridge and, with `BRGBAROUSE=1` (default), is one more, noisy condition at its far end
  (`BRGBAROSD` 1 m; the height at an end from the median pressure within `BRGBAROWIN` 2 s); the 11 exact end
  conditions stay. An innovation of `BRGBAROFLAG` (5) standard deviations or more adds the flag word `baro`.
- A short first segment is left out: with `BRGDROP=auto`, a first segment shorter than `BRGDROPLEAD` (60 s), and the
  following ones shorter than it, are left out, and the joined trajectory begins with the first segment of at least
  that length; the last segment is never left out; `BRGDROPLEAD=0` switches the rule off.
- Retries of an inconsistent bridge: a bridge whose chi-square of the end conditions exceeds `BRGCHI2` (400), or
  whose barometric test is `BRGBAROFLAG` standard deviations off, is solved again with its near end moved back (and
  optionally its far end later) by the tries of `BRGRETRY` (`3,6,9,12` s; entries `back[:delay]`). The first
  consistent try is used; when none is, the base bridge with the flag word `fail`. `BRGCHI2=0`: no test, no tries.
- `.brg` report: six columns of the barometer (baro_dz, bridge_dz, baro_innov, baro_innov_sd, baro, sd_z0) and five
  of the retries (tries, retry_back, retry_delay, nis_base, baro_base); a comment line names leading segments left
  out.

Tools
- `srif bajump <trajectory> [<segment file>]`: the `BAJUMP` rule applied to a stored trajectory, per segment.
- `srif-vrs dump-baro <file.vrs> [out.txt]`: the barometer stream, one line per sample `t_s pressure_Pa
  temperature_degC` on the device clock; `srif-vrs info --layout` also prints the barometer's layouts.

Tests and docs
- `regress/default_aria.ref` regenerated for the profile's two new log lines (the trajectory is unchanged).
- README.md: the official score of n.5 on the training recordings (instantaneous and smoothed, without and with
  the RGB camera; means over the 11 recordings 83.9 / 84.3 and 88.3 / 88.4, against 81.9 and 85.1 for n.1).
- core/README.md: the bias-jump rule, the barometer, the leading segments, the retries; docs/parked.md: four loose
  ends of the bridge.

## n.4 (2026-12-08)

The n.3 filter unchanged (same profile, same estimate). Each run has a backward-smoothed trajectory next to the
instantaneous one, and the segments of a run that restarts are joined into one trajectory.

- Backward smoothing across restarts: with `RTS=<file>`, a restart that keeps a segment writes that segment's
  records to `<file>.seg<k>`, with the map of the segment's world into the trajectory's frame; `srif smooth` smooths
  each segment with its own records (cut at the segment's last kept frame) and maps it into the trajectory's frame.
  A run of one segment writes the same records and gives the same output as before. The smoothed trajectory of a
  run: run with `RTS=<file>`, then `srif smooth <file> <trajectory> <out> [<calibration table>]`.
- Observation log (`OBSLOG`) across restarts: it goes on across a restart that keeps a segment, the lines of the
  frames after the segment's last kept frame cut off, so that it ends with every frame of every segment once, in
  frame order.
- New subcommand `srif bridge <tracks.txt> <trajectory> <out>` and script `bridge.sh <tag> <seq> [KEY=value ...]`
  (with `tools/bridge_bin.sh`: the bridge runs in the environment that `run.sh` gives the run). Every gap between
  segments is bridged with the filter's inertial model alone (samples, noise densities, bias walks, gravity, the
  Earth's rate, the pre-integrator), conditioned exactly on the full state at the near end and on 11 quantities at
  the far end that do not depend on the segment's world (body-frame velocity, direction of gravity, both biases); an
  iterated smoother. The later segments are rotated about the vertical and translated onto the bridge's end.
  Defaults: far end 15 s into the next segment (`BRGCDELAY`), near end at the last kept pose (`BRGBBACK=0`), inner
  segments shorter than 120 s left out (`BRGDROP=auto`, `BRGDROPLEN`), the inertial calibration interpolated across
  the gap from the table of `srif smooth` (`BRGCAL=interp`, `BRGCALTAB`, `BRGCALCOL`), iterated to 1e-4 m
  (`BRGITER`, `BRGMAXIT`, `BRGTOL`), segment file `BRGSEG`. Outputs: the joined trajectory, `<out>.brg` (one line
  per bridge: placement and its standard deviations, chi-square of the end conditions, flag) and `<out>.log`. It
  takes the instantaneous and the smoothed trajectory alike.
- Docs: core/README.md "Backward smoothing" (runs of several segments) and "Bridging the gaps of a run".

## n.3 (2026-12-06)

n.2 with start fixes and a tracking-lost rule in the Aria profile; the estimator restarts and keeps segments.

Profile (`aria`)
- `SEMSTART=20`: the label-map rule takes no action until 20 frames after the filter has started (a label map
  applied before the visual-inertial alignment removed tracks the alignment needed, and the start went wrong).
- `VIASN=10`: the start's safety net: a filter speed above 4 m/s within 10 s of the start discards that start and
  starts again from that frame, until a start holds.
- The elevation sky rule stays where a run has no label map: new profile key `RP_NEEDS_SEM` (run_profile.sh) drops
  the listed keys when no label map is given, so `SKYEL=-100` only applies with label maps and run.sh's `SKYEL=3`
  stays otherwise.
- `TRKPTS=10`: tracking is lost when fewer than 10 well-tracked points at a finite distance (at least 10 frames old,
  inverse distance at least 0.01 1/m) are kept at every solved frame of the last 3 s. Within 15 s of a start the
  start is discarded and tried again; later the segment ends and the run restarts.

Estimator (new switches, off unless the profile sets them)
- Restarts and segments (`restart.rs`): `DIVV=v` (with `DIVOK`, `DIVBACK`, `DIVHOLD`, `DIVK`) restarts after a
  divergence (a speed above v m/s, or a non-finite state): the poses after the last healthy frame are removed, the
  run starts again and the new segment is spliced onto the trajectory by a rotation about the vertical and a
  translation (position held over the gap, heading carried by the gyroscope). New output `<trajectory>.seg`: the
  start and one line per segment.
- Tracking lost without a speed test: `TRKLOST=share` (with `TRKMIN`, `TRKWIN`, `TRKSTART`, `TRKSN`, `TRKBACK`), by
  the median share of corner tracks the newest-frame gate rejects; `TRKPTS=N` (with `TRKPTSWIN`, `TRKPTSOK`,
  `TRKPTSLOOK`), by the count of well-tracked points at a finite distance.
- `VIASN` repeats until a start holds (`VIASNK` now 0 by default: no limit; it was 2) and drops what a discarded
  start wrote. `STARTWARN=s` (10 s, on): a warning when the trajectory begins more than s seconds after the first
  frame.
- `SEMSTART=n` for the label-map rule, also with live maps (a skipped map frame is not submitted).
- `HEALTHLOG=<file>` (`HLAGE`, `HLRHO`): a per-frame diagnostic (the newest frame's correction against its inertial
  prediction, the speed, the gate's statistics, the geometry of the points); no effect on the estimate.

Tests and docs
- regress.sh: a new pinned check `default_aria` (R_01_easy with the current profile, reference
  `regress/default_aria.ref`); `default` stays on `aria_v2`; the label-map variables of the caller's environment are
  unset.
- docs/DESIGN.md section 7 and core/README.md: restarts, tracking lost, health log.

## n.2 (2026-12-05)

The consolidation of the Aria profile. The profile of n.1 is kept as `aria_v2`.

Profile (`aria`)
- `PHXBLUR=3 PHXBK=1`: the linear cross-blurred alignment, where the recording has exposures (`RP_NEEDS_EXPO` now
  takes a list: `PLS,PHXB`).
- `SKYEL=-100`: the elevation sky rule off.
- The label-map rule `SEMKILL=1,2,3,6 SEMSKYRHO=0.005 SEMSKYAGE=10 SEMSKYIN=10`: people, animals and water dropped;
  the inside of the sky dropped, its edge only for far points. It acts only when a label map is given.

Label maps (new; nothing changes without a map)
- `SEMMASK=<file>`: maps of coarse classes per frame and camera (format in core/README.md), with `SEMKILL`,
  `SEMSKYRHO`, `SEMSKYAGE`, `SEMSKYIN`, short tracks on a class (`SEMSHORT`, `SEMSHORTAGE`, `SEMSHORTLOG`) and
  `SEMLOG`.
- `SEMDELAY=n`: maps applied n frames per image late, as from a labelling network running beside the estimator.
- `SEMLIVE=<command>`: maps computed during the run by a label-map server (`tools/sem_server.py`: the public DINOv2
  ViT-L/14 backbone in ONNX with the DINOv2 linear ADE20K head), with `SEMEVERY` (20) and `SEMSAVE`; with `SEMDELAY`
  deterministic and equal to the run on the saved maps.
- run_profile.sh: `SRIF_SEM`, `SRIF_SEMDELAY`, `SRIF_SEMLIVE`.

Other new switches, all off (the output is unchanged when they are off)
- Consider states: `CONS`, `CONSBETA`, `CONSLOG` (calibration blocks used with their uncertainty, not updated).
- Backward smoothing: `RTS=<file>` (records) and the subcommand `srif smooth` (`RTSCAL` 0 to 3).
- Front end: `PHXBLUR=2` / `3` with `PHXBK`; template renewal `PHRENEW*`; `PHCANDCORN`; the 2x2 direction weight
  `PHW2`, `PHW2SIG`, `PHW2MIN`, `PHW2GATE`; the short retry of lost points `PHRETRY`, `PHRETRYD`, `PHRETRYW`.
- Gate and strikes: `GATE2`, `GATE2AGE`, `SIG2`, `SIG2AGE`, `STRIKEYOUNG`, `STRIKEHEAL`, `SIGSTRIKE`, and the gate
  log `GATELOG`.
- Keyframes at sharp frames: `KFSHARP`, `KFSHARPPX`, `KFSHARPONLY`, `KFSHARPMAX`, `KFSHARPEXP`, `KFSHARPLOG`.
- Historical keyrigs: `HISTREHOST` (`HISTREAGE`, `HISTREMAX`) and `HISTID` (`HISTIDR`, `HISTIDK`, `HISTIDD`,
  `HISTIDN`, `HISTIDS`, `HISTIDLOG`).
- Matcher rigs switched by track length: `MRAUTO`, `MRAUTOTAU`, `MRAUTOHYS`, `MRAUTORIG`, and `TRKLOG`.

Tests and docs
- regress.sh: the `default` check pinned to `PROFILE=aria_v2`, the profile of its stored reference.
- docs/parked.md: re-acquisition beyond the keyrigs; the magnitude and the direction of gravity; section B4 (short
  retry, corner candidates, sharp keyframes as matcher rigs: built, not in the profile). core/README.md and
  docs/DESIGN.md: every new switch.

## n.1 (2026-11-28)

The first version.
- The estimator `srif`: a fixed-lag smoother in square-root information form, a photometric front end next to a
  corner tracker; TUM-VI and LaMAria; the `.vrs` reader and `srif-vrs prep`, the tracker `srif-track`, the evaluation
  `srif-eval`; single-precision and (parked) GPU builds.
- The Aria profile (since n.2 `aria_v2`): calibration states `CAL=r0t0r1t1i0i1gm` with their safe start, the
  parasitic-light row time (`PLS`), the Earth's vertical rate (`EARTHLAT`), historical keyrigs (`HIST=1
  HISTGATE=20`), with run.sh's start alignment (`VIA=10 VIAT=5 VIAFIT=5`, `VIARULE=2`); `aria_rgb` adds the RGB
  camera, `aria_v1` is the profile before.
- Scripts: build, download and preparation of TUM-VI and LaMAria recordings, ready-to-run evaluations, the official
  score's wrapper, batch runs, the regression suite.
- Docs: design overview, research log, parked ideas, reports.
