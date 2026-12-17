# srif-vrs: Aria .vrs recordings read with Meta's VRS library

The tracker (`srif-track --vrs`) and the estimator's front end (`PHVRS=`) read the images of a LaMAria recording
directly from its `.vrs` file instead of the PNG folders `raw/cam{0,1}/data` (which double the disk use). The images
are decoded by Meta's own library (`vrs::utils::PixelFrame`, the path projectaria_tools uses), and they are the same
pixels as the PNG files, byte for byte (below). The rest of the `raw/` folder (data.csv, sensor.yaml, imu0, imu1,
aria_cal.txt, mocap0, expo.csv) is still read from the folder; since 2026-11-27 `srif-vrs prep` writes it from the
`.vrs` alone, byte for byte as `tools/lamaria_vrs.py --no-images` did (section `prep` below): no Python and no
projectaria_tools are needed any more to run on a LaMAria recording.

## Route

Meta's open-source C++ VRS library (github.com/facebookresearch/vrs), built as static archives, a thin C++ shim with
a C interface (`cpp/shim.{h,cpp}`), and this Rust crate on top (safe API, a pool of readers for threads). No
bindgen, no Python at run time.

- `build_vrs.sh` builds it from scratch (no root): downloads the pinned source archives (VRS at b38c596 = the commit
  projectaria_tools pins, version 1.4.0; Facebook Ocean at 5fca1d27 = the commit VRS pins; sha256 in
  `build_vrs.sha256`) to `$VRS_PREFIX/{dl,src}` (default `~/vio_ref/vrs_src`; or `VS=`), builds the libraries `vrslib` and `vrs_utils` (no
  tools, samples, tests) through `srif/tools/memguard.sh`, and merges VRS + Ocean into `$VRS_PREFIX/lib/
  libsrif_vrs_deps.a` (20 MB). The build tree is removed (`KEEP=1` keeps it). About 10 minutes with 2 jobs.
- System packages it needs (installed by root once): `pkg-config libboost-dev liblz4-dev libzstd-dev libxxhash-dev
  libturbojpeg0-dev libjpeg-dev libpng-dev rapidjson-dev libeigen3-dev libfmt-dev`, cmake, ninja, g++. Boost is used
  header-only. Two things VRS's CMake would otherwise `git clone` at configure time are given instead: rapidjson
  (`-DRAPIDJSON_INCLUDE_DIR=/usr/include`) and Ocean (`-DFETCHCONTENT_SOURCE_DIR_OCEAN=`, the pinned archive; Ocean
  has no Ubuntu package and needs Eigen3). No source file of VRS or Ocean is modified.
- `build.rs` compiles the shim with `cc` against `src/vrs` and links `libsrif_vrs_deps.a` statically and the system
  libraries dynamically (turbojpeg, jpeg, png16, z, lz4, zstd, xxhash, fmt, stdc++). `VRS_PREFIX` overrides
  `~/vio_ref/vrs_src`.

Build (own target directory, as all builds):

    srif/vrs/build_vrs.sh                                                    # once: the C++ library
    JOBS=2 TARGET=vrs srif/build.sh build --release -p srif-vrs              # the crate and its CLI
    JOBS=2 TARGET=vrs srif/build.sh build --release -p srif -p srif-track -p srif-vrs -p srif-eval --features srif/vrs,srif-track/vrs
                                                                             # estimator + tracker that can read .vrs

The feature `vrs` of `core` (package `srif`) and `track` is optional and off by default: the default build does not
need the library and computes exactly what it did (checked below). `run.sh`, `tracks.sh` and `get_lamaria.sh` take the
binaries of `target/vrs` (`SRIF_BINDIR`, `srif/README.md`).

## API (`src/lib.rs`)

    let r = Recording::open("seq.vrs")?;               // index read, first configuration records
    r.streams()                                         // StreamInfo { id: StreamId {type_id, instance}, name, n_data, n_config }
    StreamId::SLAM_LEFT / SLAM_RIGHT / RGB / IMU_RIGHT / IMU_LEFT, id.label() ("camera-slam-left", projectaria's labels)
    r.config_value(id, "image_width" | "image_height" | "nominal_rate")
    r.times_ns(id)                                      // data-record times from the index (ns; may differ by 1 ns from the capture time)
    r.capture_times(id)                                 // capture_timestamp_ns of every record (exact; reads each record's metadata)
    r.image(id, index, decode)                          // Image { w, h, channels, d, meta }
    r.image_at(id, t_ns)                                // the image nearest to t_ns within 1 ms (our file names)
    r.meta(id, index), r.encoded(id, index)             // metadata only; the JPEG bytes as stored
    r.slam_names()                                      // the stamps that name the images of raw/cam0, cam1 (lamaria_vrs.py's rule)
    r.imu(id, start, n), r.imu_each(id, |chunk| ..)     // ImuSample { capture_timestamp_ns, gyro, accel (f32, as recorded), temperature, valid flags }
    r.calib_json(), r.file_tag(name), r.stream_tag(id, name), r.layout_text(id, index, config)

`ImageMeta` holds `capture_timestamp_ns, exposure (s), gain, temperature (degC), frame_number`, the record's index
time, the encoded size and the VRS image format. What the streams hold (all LaMAria recordings alike): the SLAM cameras
(1201-1 left, 1201-2 right) are 640x480 8-bit grey JPEG at 20 Hz (OV7251); camera-rgb (214-1) is 1408x1408 colour
JPEG at 10 Hz (IMX577), decoded to RGB (3 bytes per pixel); imu-right (1202-1, BMI085) 1000 Hz, imu-left (1202-2,
BMI263) 800 Hz; the IMU samples carry a temperature only about once per second (NaN otherwise). The factory
calibration is the file tag `calib_json` (also in each stream's configuration record).

Threads: a `Recording` is `Sync`. Each call takes a VRS reader (one open file with its own buffers and its own copy
of the file index) from a pool and returns it. A JPEG image is only read under the reader (its encoded bytes, ~10 KB)
and decoded outside it by a per-thread decoder (the same `PixelFrame::readJpegFrame`), so one reader serves all
threads: the pool holds one reader by default; `set_max_readers(n)` lets it open more (each costs the index again:
~190 MB and 0.3 s to open for a 30-minute recording with 3.5 million records, 0.1 GB / 0.02 s for 2.5 minutes).

Times (`srif-vrs bench`, 400 consecutive left images, page cache warm, ms per image; 4 threads: wall time / images):

| | 1 thread PNG | 1 thread VRS | 4 thr. PNG | 4 thr. VRS, 1 reader (default) | 4 thr. VRS, 4 readers | 4 thr. VRS, all under one mutex |
|---|---|---|---|---|---|---|
| R_01_easy | 1.80 | 0.67 | 0.47 | 0.18 | 0.18 | 0.68 |
| R_12_10cp | 1.77 | 0.68 | 0.46 | 0.17 | 0.17 | 0.65 |
| sequence_3_17 | 1.86 | 0.77 | 0.48 | 0.21 | 0.26 | 0.77 |

(PNG: read + decode of the 8-bit PNG with the `png` crate, as the tracker does; VRS: read + JPEG decode.) A mutex
around read and decode would serialize the decoding (0.65-0.77 ms per image whatever the thread count); with the
decoding outside the reader one reader is as fast as four, at a quarter of the memory.

## CLI

    srif-vrs info <file.vrs> [--layout]                 # streams, rates, image sizes, tags, first images; --layout: DataLayouts
    srif-vrs dump-image <file.vrs> <stream|label> <index|@t_ns> <out.png>
    srif-vrs dump-imu <file.vrs> <stream|label> [out.csv]
    srif-vrs dump-baro <file.vrs> [out.txt]             # the barometer baro0: lines `t_s pressure_Pa temperature_degC`
    srif-vrs check-png <file.vrs> <raw dir> [--all | --n N] [--seed S] [--threads T] [--cams 0,1]
    srif-vrs bench <file.vrs> <raw dir> [--n N] [--threads T]
    srif-vrs prep <file.vrs> <sequence dir> [--imu1]    # <sequence dir>/raw/ from the recording (section `prep`)

`dump-baro` reads only the records of the barometer stream (`baro0`, 247-1), through the file's index. Its data layout
holds `capture_timestamp_ns` (int64), `temperature` (double, degC), `pressure` (double, Pa) and `altitude` (double,
not filled: 0); the configuration record holds `sample_rate` and `sensor_model_name`. One line per sample: the capture
time in seconds on the device clock (the clock of the images and the IMU samples), printed exactly from the integer
nanoseconds with 9 decimals, the pressure and the temperature with 3 decimals. This is the input of `srif bridge`'s
`BRGBARO` (core/README.md, "Bridging the gaps of a run"). `info --layout` also prints the barometer's layouts.

`check-png` is the identity test: for every selected `t,name` of `raw/cam{c}/data.csv` it decodes the PNG and the
recording's image at t and compares the bytes; it also checks that every stamp of data.csv names a record (by the
converter's rule), the capture time against the name, and that the lookup by time found that record.

## prep: the raw/ folder from the recording (2026-11-27, `src/prep.rs`)

    srif/target/<t>/release/srif-vrs prep ~/data/lamaria/dl/<seq>/<seq>.vrs ~/data/lamaria/<seq>          # [--imu1]

(`srif/get_lamaria.sh <seq>` downloads a recording and runs `prep --imu1` on it; the data root is `SRIF_DATA`, default
`~/data`.)

writes `<sequence dir>/raw/` as `tools/lamaria_vrs.py <vrs> <dir> --no-images` did (and with `--imu1` what
`tools/lamaria_imu1.py` adds), in 3-60 s per recording (one thread, 0.25 GB), without Python or projectaria_tools:

| file | content | read by |
|---|---|---|
| `cam{0,1}/data.csv` | `t,t.png` per image; cam1 takes cam0's stamp at the same index when within 1 ms (`Recording::slam_names`) | tracker (both), estimator (cam0: the frames' names) |
| `cam{0,1}/expo.csv` | `t_ns,exposure_s,gain,temperature_degC` per image (%.9g, %.6g, %.6g), t as in data.csv | estimator (PLS), `run_profile.sh` (RP_NEEDS_EXPO) |
| `cam{0,1}/sensor.yaml` | T_BS = T_imu-right_camera (%.12g), intrinsics f f cx cy, the 12 Fisheye624 coefficients, valid radius | tracker |
| `cam{0,1}/data/` | empty (the images are read from the .vrs; `run.sh` / `srif_tracks.sh` then pass the .vrs) | `run.sh`, `srif_tracks.sh` (no PNG there) |
| `aria_cal.txt` | per camera `f f cx cy k0..k5 p0 p1 s0..s3` (%.12g) | estimator (PHCAL) |
| `imu0/data.csv` | imu-right rectified, on the gyro's time (t - offset_gyro, rounded half to even), accelerometer interpolated there (%.10g) | tracker; estimator only with td / ta in CAL or IMURAW=phdir |
| `imu0/sensor.yaml` | the fixed noise values of the benchmark's calibration files | tracker |
| `mocap0/data.csv` | `<sequence dir>/pgt.txt` reordered (t, p, qw qx qy qz; %.9f); skipped with a message when there is no pgt.txt | `srif-eval ate` |
| `imu1/data.csv`, `imu1/extr.txt` (`--imu1`) | imu-left as imu0; its pose in the imu-right frame (R row-major, t; %.12g) | nobody (estimator, tracker, evaluation, run scripts) |

What projectaria_tools computed and where the port takes it from (projectaria_tools sources, `core/calibration`;
module doc of `src/prep.rs`):

- Calibration: the JSON of the file tag `calib_json`, parsed as `loader/SensorCalibrationJson.cpp`: camera
  `Projection.Params`, `T_Device_Camera`, `TimeOffsetSec_Device_Camera` (0 when absent; on the LaMAria recordings it is
  absent), valid radius from `ConfigData.ValidRadius` or else the Gen1 default of `ConfigData.cpp` (330 px for the SLAM
  cameras; the recordings have no ConfigData); IMU `Model.RectificationMatrix` (JSON rows = matrix rows), `Bias.Offset`,
  `TimeOffsetSec_Device_Accel / _Gyro`, `T_Device_Imu`. A transform is Sophus' SE3 of the unit quaternion
  `[w, [x, y, z]]` (normalized by the SO3 constructor) with Eigen's `toRotationMatrix`: `T_Device_Imu` equals
  projectaria_tools' `to_matrix()` bit for bit. The image size must be the calibration's (640 x 480), otherwise
  projectaria_tools would have rescaled the parameters: `prep` stops with an error.
- `raw_to_rectified_gyro / _accel` (`ImuMagnetometerCalibration.cpp`): `M^-1 (raw - bias)` with Eigen's closed-form 3x3
  inverse (cofactors times 1/det). The formula is from the source; the order of the floating-point operations was
  pinned against projectaria_tools 2.4.0's own output (the wheel of `~/vio_ref/aria_venv`) (`out/jobs/vp_pyref.py` of the estimator directory: the first
  3000 samples of both IMUs of sequence_2_11 printed with repr): of the orders tried (with and without fused
  multiply-add in the inverse and the product), only `a0 d0 + (a1 d1 + a2 d2)` per row without FMA matches all 12000
  values; the two possible summation orders of the determinant give the same inverse on all 200 matrices of the 50
  recordings, so they cannot be told apart and do not matter here.
- Time offsets and interpolation: output time = capture time - offset_gyro x 1e9 (float64), `int(round())` = round
  half to even; accelerometer at those times by `numpy.interp` of the samples at capture time - offset_accel x 1e9,
  ported literally (numpy's `binary_search_with_guess`, slope (f1 - f0) / (x1 - x0), `slope (x - x0) + f0`).
- Transforms between sensors (sensor.yaml, extr.txt): `R_i^T R_x, R_i^T (t_x - t_i)` in closed form; the scripts used
  numpy's LU inverse and matrix product, which differ from it in the last bits of most entries (up to 5.6e-16 absolute
  on sequence_2_11); at %.12g this has not changed a printed digit on any recording.
- Number formats as Python prints them: `%.Ng` (`rgb::py_g`, plus `nan`), `%.9f` (Rust's `{:.9}`, also round half to
  even on exact ties), `%.0f` of the valid radius; unit tests in `src/prep.rs` (parsing, rectification against
  projectaria_tools' values, numpy.interp, formats, mocap) run without a recording.

Checked (2026-11-27; scripts and outputs `out/jobs/vp_*`, `out/vrs_prep/`, report `report/vrs_prep.md` of the
estimator directory): with `--imu1`, every file byte-identical to the Python-written folder in `~/data/lamaria/<seq>/raw`
on all 50 recordings on disk (training and test, both glasses, day and night; test recordings without pgt.txt have no
mocap0 on either side). End to end on sequence_2_11: tracks (`srif-track lamaria --vrs`, all four files and the logs)
`cmp`-identical from the two folders; estimator (`build/srif_u6`, run.sh's configuration + profile aria.env, 600
frames) trajectory without the wall-time column, observation log and RPE summary identical.

## Results (2026-11-24)

Logs and scripts in `experiments/msckf_curvature_cpp/causal/sliding_marg/real/out/jobs/vr_*` (vr_final.log,
vr_check_R_01_easy.txt, vr_checkall.txt, vr_trkcmp_*.txt, vr_est_*.txt).

- Pixels: identical in every frame compared: all 2898 + 2898 frames of R_01_easy; 300 random frames of each camera of
  R_02..R_07, R_11, R_12, R_13, sequence_1_19, 1_20, 2_11, 2_12, 3_17, 3_18, 4_10, 4_11 (both devices). The decoder is
  the system's libjpeg-turbo 2.1.5 (the PNGs were written through projectaria_tools 2.4.0 with its bundled
  libjpeg-turbo 3.0): the integer IDCT that libjpeg's defaults select gives the same output.
- Time stamps: the capture_timestamp_ns of every record equals the PNG name (cam0), resp. is within 1 ms of it (cam1:
  the converter names a right image by the left one's stamp); the index's double-precision record times differ from
  the capture times by 1 ns in 11279 of 621544 SLAM records (1.8 %), which the nearest-within-1-ms lookup absorbs;
  `slam_names()` and `capture_times()` read the exact capture times from the records.
- camera-rgb: frame 724 of R_01_easy decoded to RGB is identical to projectaria_tools' (5947392 values).
- IMU: timestamps and values (float32) identical to what projectaria_tools reads; the converter's transformation
  (factory rectification of gyro and accelerometer, time offsets, accelerometer interpolated at the gyro times)
  applied to these samples reproduces raw/imu0 and raw/imu1 line for line.
- Tracker (`srif-track lamaria`, 4 threads): tracks files (c0, c1, 2, 2ns) and logs `cmp`-identical from PNG and from
  .vrs on R_01_easy (5784 images) and R_12_10cp (40558 images); the default build gives the same files. Decoding per
  image 1.37-1.75 ms from the .vrs against 2.9 ms from PNG; whole run R_12_10cp 168.5 s against 185.5 s.
- Estimator (`srif`, PHVRS against PHDIR): trajectories (without the wall-time column) and observation logs
  identical on 300 frames of R_01_easy (also equal to `build/srif_u1` and to the default build of this code), on all
  of R_01_easy and all of R_12_10cp (10140 frames; 208.8 s against 210.4 s: the front end prefetches its images, so
  the decoding time hardly shows).
- `.vrs`-only operation end to end (R_01_easy): `lamaria_vrs.py --no-images` + `lamaria_imu1.py` write a 24 MB folder
  (929 MB with images) whose files are identical to the full conversion's; tracker and estimator on it with the .vrs
  give the same tracks and trajectory as on the PNGs.
