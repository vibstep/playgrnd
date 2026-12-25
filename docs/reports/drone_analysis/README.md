# Scripts of the drone analyses

The scripts with which the analyses of [../drone_analysis.md](../drone_analysis.md) were made. They were written
during the work, one question at a time; paths are arguments or the variables below.
They are material for tools, not tools: constants of the data sets are in the code (the frame rate, 9.807, the
focal length 448 of the Masala cameras, the names of the sixteen sequences).

## Running them

    export SRIF_PYLIBS=<a directory with numpy>     # only where "python3 -I" does not find numpy
    python3 -I docs/reports/drone_analysis/posyaw.py ~/data/uzhfpv/indoor_45_14 work/out/indoor_45_14_rel.txt 10

- Python scripts are run with `-I` from the repository's directory (the recordings are downloaded data).
- A UZH-FPV sequence directory is `$SRIF_DATA/uzhfpv/<seq>` (with `mav0/`, `groundtruth.txt`, `timeshift.txt`,
  `times.txt`); a flight sequence directory is `$SRIF_DATA/flight/<seq>` (with `mav0/`, `unit_attitude.csv`).
  `SRIF_DATA` defaults to `~/data`, as in `tools/paths.sh`.
- A trajectory is `work/out/<seq>_<tag>.txt`, a state log `work/out/<seq>_<tag>.states` (a run with
  `STATELOG=<absolute path>`), a tracks file `work/tracks/<set>/<seq>_st.txt`.
- `rpg_check.py` wants `RPG_EVAL=<a clone of rpg_trajectory_evaluation>`; `climb.py` wants `TRACKS=<tracks file>`.
- Several scripts take the camera-to-IMU shift from the environment where the ground truth is on the camera's
  clock: `TAU=$(cat <seq>/timeshift.txt)` (`gbias.py`, `accscale.py`).

## UZH-FPV

Status: **same** = run again on 2026-12-24 on the stored data and runs, and the figure quoted in the document
came out again; **ran** = run again, no stored figure to compare with; **not run** = not run again, with the
reason.

| script | arguments | what it prints | section | status |
|---|---|---|---|---|
| `rpg_check.py` | `<groundtruth.txt> <trajectory>` | the relative errors by the reference toolbox's own functions | U1 | same (0.4705 %, 4252 samples) |
| `gt_td.py` | `<seq dir>` | the shift at which the gyroscope fits the ground truth's body rate, by components and by norms | U6 | same (+10 ms) |
| `tilt.py` | `<groundtruth.txt> <trajectory>` | tilt of the estimate against the ground truth, the best time shift, the constant part | U7 | ran |
| `xcal.py` | `<seq> <match dump>` | the small rotation of the second camera from the epipolar residuals, over all matches and in six parts | U12 | not run: its input was a dump of the tracker (`SRIF_TRACK_XDUMP`) that the code no longer writes; the fit itself is `--xcal` in `track/src/klt.rs` |
| `poserr.py` | `<groundtruth.txt> <trajectory>` | ATE against a time shift, scale, along-track and vertical error, speed ratio | U14 | ran |
| `accscale.py` | `<seq dir> [g]` | accelerometer against the specific force from the ground truth: scale and bias per axis, one scale | U15, U37 | same |
| `scalet.py` | `<groundtruth.txt> <trajectory> [window s]` | path-length ratio per window, with the bias states | U16, U21 | ran |
| `tstd.py`, `maskstat.py` | see the files | per-pixel sd over time of a stack of images, and its statistics | U20a | not run: they read the unpacked images of the data set's archive |
| `gbias.py` | `<seq dir> [<trajectory> or -] [window s]` | the gyroscope bias that the ground truth's rotation implies per window, next to the estimator's | U18, U28 | same (its ground-truth columns) |
| `gscale.py` | `<seq dir>` | least squares gyroscope = M w + b against the ground truth's rate, over 0.1, 0.2, 0.5 s | U22 | same (residual 0.0054 against 0.0058) |
| `exact_t.awk` | `-v d=<shift s> <mav0/cam0/data.csv> <trajectory>` | the trajectory with every stamp put on its frame's time, plus d | U24 | ran |
| `gt_clock.py` | `<seq dir> ...` | the ground truth's position clock and orientation clock against the IMU's | U25 | same (-16.6 ms) |
| `rotdrift.py` | `<seq dir> <trajectory> [window s]` | rotation error rate in body axes per window, mean, and a fit against the rate | U27 | same (+4.10 mrad/s at 0.63 rad/s) |
| `posyaw.py` | `<seq dir> <trajectory> [window s]` | yaw of the path against the true path and yaw between the attitudes, with slopes | U27 | same (-4.25 mrad/s) |
| `poslag.py` | `<seq dir> <trajectory> [window s]` | best time lag, scale and yaw per window; slopes and the mean scale | U27 | same (1.0129) |
| `cmp.sh` | `<tag> <seq> ...` | one line per run: score, yaw slope, mean scale, z bias every 6 s | U27 | same |
| `restnorm.awk` | `<imu csv>` | the accelerometer's mean and norm in the quietest second of the first 40 s | U37 | same (10.196) |
| `restbias.awk`, `restacc.awk` | `-v r=<rest end s> -v ld=<landing s> <imu csv>` (the two times from `tools/uzhfpv_takeoff.awk`) | gyroscope means, or accelerometer means, in the quietest second before the take-off and after the landing | U29, U37 | `restbias.awk` same (z -3.3 to -4.2 mrad/s on indoor_45_14); `restacc.awk` ran |
| `gyroyaw.py` | `<seq dir> <t before> <bias x y z> [<t after> <bias x y z>]` | the gyroscope integrated alone against the ground truth's yaw | U30 | same (+1.65 mrad/s, +0.17 %) |
| `accbias_t.py` | `<seq dir> [<trajectory> or -] [window s]` | accelerometer and gyroscope against the ground truth per window, next to the estimator's biases | U38 | ran |
| `tables.sh` | `<tag> [<base tag>]` | markdown rows: every sequence and the pooled groups | U33 | ran (the present default: 0.445 % / 0.0154) |
| `quiet.py` | `<mav0> ...` | the tracker's quiet-second score over the first 4 s | U41 | ran (0.138) |
| `xtable.py` | `<tracks dir> [<suffix> <suffix>]` | the live stereo fit against the whole-recording fit, per sequence | U45 | same (largest differences 0.5, 1.5, 1.4 mrad), after its file names were made arguments |

Variants that are folded in: `gbias.py` and `accscale.py` read `TAU`;
`restacc.awk` is `restbias.awk` printing the accelerometer; `accbias_t.py` has its fix for a run without a
trajectory. A variant of `gscale.py` with other intervals was not kept.

## Flight recordings

| script | arguments | what it prints | section | status |
|---|---|---|---|---|
| `stamps.py`, `stamps2.py` | `<bag>`, `<bag> <cache>` | what the stamps of a ROS 1 bag are; the regular clock under them | F2, F3 | same (period 10.000131 ms, ratio 6.250000, 5180 of 5180 pairs); a minute per bag |
| `tools/flight_td.py` | in `tools/` | camera-to-IMU time offset from the tracks | F4 | in the repository's tools |
| `analyse.py` | `<mocap csv> <trajectory> [gap s]` | positions against the ground truth: errors, scale by part, body-frame rotation | F7 | same (7.44 degrees) |
| `flight_tilt.py` | `<seq dir> <out prefix> <tag> ...` | body tilt against the inertial unit's own attitude, with `th0` and `ba` | F13 | ran |
| `baseline.py` | `<tracks> <mocap csv>` | the stereo baseline from the disparity of the ground against the height | F14 | ran |
| `dist.py` | `<mocap csv> <trajectory> ...` | estimated over true path length | F16 | ran |
| `parallax.py` | `<tracks> <first s> <last s>` | life and image displacement of tracks; displacement across the cameras | F17 | same (190 px, 3.1 px) |
| `scale_t.py` | `<mocap csv> <ground m> <trajectory> ...` | per 30 s: height, speed, estimated over true distance of each run | F19 | same |
| `scale_dir.py` | `<mocap csv> <trajectory> <t0> <t1>` | the same ratio by direction of flight in the body | F20 | ran |
| `stereo_resid.py` | `<tracks> <trajectory> <states> <mocap csv> [fix_scale]` | a direct fit of the second camera to triangulated tracks | F21 | same (residual 0.98 px); 12 minutes |
| `verg.py` | `<states> <t0> <t1> <scale ratio> <height m>` | the stereo rotation states and the vergence that would give scale 1 | F22 | same (-1.90 mrad) |
| `relrot.py` | module | the rotation of the second camera in the first, composed from the tracks file's chain and the states | F22 | used by the three below |
| `verg_t.py` | `<tracks> <step s> <states> ...` | that rotation about the first camera's y, per step | F22 | ran |
| `climb.py` | `TRACKS=<tracks> ... <mocap csv> <ground m> <step s> <t end> <tag=trajectory,states> ...` | per step of a climb: height, speeds, scale, vergence | F24 | ran |
| `start_v.py` | `<mocap csv> <ground m> <t end> <tag=trajectory,states> ...` | per second from the start: true and estimated speed, vergence, z bias | F25 | ran |
| `imu_dv.py` | `<imu csv> <mocap csv> <rest0> <rest1> <a0> <a1>` | the change of vertical speed from the accelerometer alone against the truth | F26 | same (0.931) |
| `imu_psd.py` | `<imu csv> <t0> <t1>` | spectral density of the six inertial channels by band | F26 | same (the whole table) |
| `cut_sum.py` | `<mocap csv> <tracks> <tag[:calset]> ...` | per short run: climb and cruise ratios, composed stereo rotation, `th0`, bias | F28 | same (1.029 / 1.040, 1.019 / 1.034) |
| `cutrun.sh`, `cutrun2.sh` | see the files | two estimator runs on the first 1700 frames, then `cut_sum.py` or `climb.py` | F28 | not run: they start estimator runs |
