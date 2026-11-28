# srif-gpu: CUDA kernels of the srif system

Kernels of the corner tracker (`cuda/track.cu`), the photometric front end (`cuda/photo.cu`) and the estimator
(`cuda/est_solve.cu`, `cuda/est_slide.cu`, `cuda/est_store.cu`), compiled by `nvcc` from `build.rs` into a static library (`-fmad=false`,
`sm_75`; `GPU_ARCH`, `NVCC_CCBIN` override), with thin FFI declarations and Rust wrappers that own device buffers
(`src/rt.rs`: `Stream`, `Event`, `DBuf<T>`, pinned `HBuf<T>`; `src/{track,photo,est}.rs`). CUDA runtime linked
statically, cuBLAS/cuSOLVER dynamically (rpath from `DEP_SRIFCUDA_LIBDIR` in the binaries' build scripts). No Rust
CUDA framework. Without the toolkit the build stops with a message naming `CUDA_HOME`; the crate is only an optional
dependency (the estimator `srif` and the tracker `srif-track`: feature `cuda`), so the rest of the workspace builds
without CUDA. The scalar type of the estimator and front-end kernels is `real` (`cuda/real.h`; Rust: `srif_gpu::Real`):
double, or float with the feature `f32` (`-DSRIF_F32`), which the estimator's own `f32` feature turns on; see "Single
precision" below.

## Build, run, test

    CUDA_HOME=/usr/local/cuda-13.5 TARGET=mcuda srif/build.sh build --release -p srif --features cuda        # srif
    CUDA_HOME=/usr/local/cuda-13.5 TARGET=mcuda32 srif/build.sh build --release -p srif --features cuda,f32
    CUDA_HOME=/usr/local/cuda-13.5 TARGET=cuda_trk srif/build.sh build --release -p srif-track --features cuda
    CUDA_HOME=/usr/local/cuda-13.5 TARGET=cuda srif/build.sh test --release -p srif-gpu -- --test-threads=1 --nocapture
    CUDA_HOME=/usr/local/cuda-13.5 TARGET=cuda32 srif/build.sh test --release -p srif-gpu --features f32 -- --test-threads=1

Estimator: `GPU=1` (all stages) or `GPU=1 GPUSTAGES=photo,solve,slide` (a subset); `GPUCHK=1` runs every GPU solve
also on the CPU from the same state and prints the differences (`PROF=1`: `PROFN chk: ...`); `GPUCHOL=1` dense solve by
cuSOLVER Cholesky (experiment). The second version (2026-11-24, section "Rows resident on the device" below) adds, all
on by default where they apply: `GPURES=1` the rows of the points live on the device (`0`: on the host, the first
version; `2`: verification, every operation on the rows done on both and compared), `GPUMIX=1` (single precision) the
normal equations accumulated in double, `PHPRE=1` (single precision) the front end's predictions, warps, epipolar
traces and new-point geometry on the device (`0`: on the host, the CPU's bits). Switches back to the first version's
kernels (CPU operation order) while comparing: `ESWARP=0` (elimination: thread per point), `GPUORDER=1` (CT gy),
`RESPULL=1` (rehosting on the host). Tracker: `--gpu` (`--timing <file>` per-frame stage times). Scripts (estimator
directory `out/jobs/`): `gp_run.sh` (run.sh + `TRKFILE=`, `OBSIN=`), `gp_pair.sh` + `gp_cmp.py` (CPU vs GPU frame by
frame), `gp_chk.sh`, `gp_full.sh`, `gp_time.sh` + `gp_time.py`, `gp_trk_time.sh`, `gp_fe_time.sh`, `gp_nsys.sh`.

Tests: `tests/track.rs`, `tests/photo.rs` compare every image kernel with the CPU function on images of LaMAria
R_01_easy and TUM-VI room1: **exact bits required** (equalization, pyramids, Scharr, corner response, remap, LK
positions/status; front-end pyramids, samples, cells, templates, linearizations incl. the AVX2/FMA sum order, eig2,
alignments, traces, new points). `tests/est.rs`: tall products (1e-13 relative to the largest entry, deterministic
bit for bit between calls), Cholesky and QR (residuals). The estimator kernels are verified on real runs by
`GPUCHK=1` (below), since their inputs are the live state of a solve.

## Which stage runs where

| stage | GPU | CPU (and why) |
|---|---|---|
| tracker | equalization, pyramid + Scharr, corner response + local maxima, all LK searches of a frame in one launch (warp per track), cross-camera LK, Aria remap; pyramids/anchors stay on the device | PNG decoding (now the largest cost), mask, min-distance selection, cornerSubPix, epipolar RANSAC, output |
| front end | image conversion + pyramid, `cell_best`, templates (resident slots), all alignments / epipolar traces of a frame in one launch, new-point batches; (PHPRE=1) predictions, warps and epipolar traces of the live points, rays / estimator coordinates / stereo warps and places of the new-point candidates, written as the jobs | PNG decoding; the decisions (which points, in which order, the counters); (PHPRE=0) the camera models |
| solve | per-point reduction (warp per point, observation model of `obs4.rs`), class sums, tall products (own split-K kernel), C dl, CT gy, cost, step of the points; (GPURES=1) the prior rows of the active points and CT gathered from the store | layout (classes, the order of the points), inertial factors (overlap the device), scatter into H (in double with GPUMIX), dense LDLT (N = 175-357, in double) |
| slide (GPURES=1) | the rows of every point with rows, kept across frames: new rows from the observations and their reduction on the point's columns, columns added / moved / removed, the latents' Gram matrix (double) and rotation, the elimination of dense scalars (census, scalar by scalar, new rows in place), rehosting, the rows given up to the dense block as their Gram matrix (double) | the dense block (K x K: its QR with the rows given up as a triangle, the elimination's triangularization, the latents' whitening from the Gram matrix, eigen-decomposition), the bookkeeping of points / frames / observations |
| slide (GPURES=0) | elimination of dense scalars: census + one pass over the coupled points (thread per point) | dense QRs, latent rotation/selection, per-point linearization and QR of new rows, rehosting: the point rows live on the host (the first version) |

## Rows resident on the device (second version, 2026-11-24)

The first version (sections below) kept the CPU's operation order in every kernel and the rows of the points on the
host: each elimination uploaded and downloaded them, and the latents, the linearization of new rows, the row ingestion
and the rehosting stayed on the CPU. With every stage on the GPU, single precision took 26 ms per frame at load 18
(15.1 ms at load 9, below) and the card was busy 14-20 % of the time. The second version keeps the rows on the device
and does the slide there; bit-identity with the CPU is no longer a goal (accuracy is checked against the CPU by runs).

**The store** (`core/src/dstore.rs`, `cuda/est_store.cu`, the store variants of `cuda/est_slide.cu`). A point that
has rows owns a slot: at most 3 rows of `W = LD + KCAP + 1` scalars, `[point | dense (KCAP) | rhs]`, row-major, the
dense columns behind K kept zero (so a new frame's columns cost nothing; KCAP grows by copying when K passes it). The
host keeps only the number of rows of each point (`Pt::a` is an m x 0 shell, `Pt::d` empty: host code that would read
values fails at once). Operations, each one or a few launches on the store's stream:

| operation (host function) | on the device | to / from the host |
|---|---|---|
| new rows from the observations, reduction on the point's columns (`process_points`: `ingest_ob` + `reduce_blocks`) | `k_ingest`: a block per point, a thread per observation (residual at the estimates, Jacobians at the linearization points, Huber weight, gating), the rows stacked under the old ones, Householder on the 3 point columns with the rank test of `partial_qr`; the rows given up compacted in point order (`k_pend_scan`, `k_pend_compact`) and reduced to their Gram matrix in double (`k_gram_dense_c`, 2 x 2 tiles in double shared memory, partials summed in order) | up: per point slot/frames/observations, frame tables; down: per point counts, the (K+1)^2 Gram matrix; the host takes its triangular factor (semidefinite Cholesky in double, `Ingested::rows`) into the dense block's QR |
| dense columns added (`add_cols`) | nothing (columns behind K are zero) | - |
| columns moved / removed (`to_latents`, `elim_free`, the elimination's non-coupled points) | `k_store_map_cols` (a block per slot, the row through shared memory) | the map |
| latents (`compress_latents`) | `k_store_gram`: G = sum of the points' rows' outer products on the latent columns, in double; `k_store_rot`: the latent columns times X | down G (l x l); the host forms Rall'Rall = Rx_l'Rx_l + G + 1e-12 I and Rall^-T G Rall^-1 (the coupling of SEL=0) in double, its eigen-decomposition, X; up X |
| elimination of dense scalars (`elim_scalars`) | `k_census_s`; then scalar by scalar `k_es_countfill` (one block: the number of points coupled to the scalar now, the tables of its weighted dense row) and `k_esw_step` (a warp per point: `StepJob::point`, lanes over the columns, the point's small store in shared memory), `k_esw_combine`, `k_es_write` (new rows in place, other points lose the columns) | up: the dense block's rows of the scalars; down at the end: the statistics, the counts. In single precision the census-based one-pass of the CPU is void in half of the eliminations (couplings at rounding level change on the way), so the device always goes scalar by scalar (the CPU's fallback, its reference semantics) without a host round trip between scalars |
| change of host (`rehost_all`) | `k_store_rehost` (a warp per point): the rows on the old parameters to the new ones and the two hosts' and the camera position's columns | up per point the 3 x 3 Jacobian, three blocks and two deviations (`Win::rehost_geo`, the host part of `rehost`) |
| the value of a point from its rows (`add_frame`, the front end's `ph_value`) | `k_store_values`: R_kk and d - C dl of the points without raw observations and with 3 rows | down 12 numbers per such point, once per frame (`Pt::rkv`) |
| the solve's tables (`layout`) | `k_store_gather`: the prior rows of the active points (a0 a1 a2 d) and CT on all K columns | up the slots in the order of the solve |
| anything else that needs rows (the sequential elimination, POL=2, whitening not positive definite) | - | all rows down, the host path, all rows up (`ds_host_begin` / `ds_host_end`; counted as "PROFN res: host paths ...") |

Eligible: the reference configuration and everything without lifted points, BODYCHART, MATMARG, LOGRHO, RELIN, CHK,
GAUGE, REHOST, states of calx.rs, covariance (simulation), GPUCHK; SEL=0; POL 0-2 (otherwise the rows stay on the
host, with a message).

**Mixed precision** (`GPUMIX`, default in single precision; `gsolve.rs` `linearize_gpu_mixed`): the per-point work stays
in single precision on the device; the prior's R'R and gradient, the inertial factors' J'J and J'r (from their
single-precision Jacobians), and the sums of the device's pieces (class blocks, CT XCt', W CT', CT gy) are formed in
double on the host, and the step is solved on that double system. The device's own products stay in single precision
(in double they would cost 0.17 ms per launch). Together with the double Gram matrices of the latents and of the rows
given up, this recovers most of what single precision lost (table below).

**The front end** (`PHPRE`, default in single precision): `ph_pre_k` computes per live point and camera the
prediction, the warp, the image-circle test and the epipolar trace (the camera models of `photo::Kb`, Aria Fisheye624
and Kannala-Brandt) and writes the alignment job (mode 4: lost before the alignment, nothing to align); `ph_newgeo_k`
computes per new-point candidate the three rays (Newton unprojection), the horizon test, the estimator coordinates and
the stereo warp and places, and writes the NEWPT job. One upload of the requests, two launches, one wait; the host
keeps the decisions and the counters (same order, same rules). In double the transcendental functions in double make
these kernels slower than the host (PHPRE defaults to 0 there).

Other kernels of this version: `k_gemv_par` (CT gy: 32 lanes per entry, summed in shared memory; 76 -> 5 us).
Tried and dropped: a blocked Cholesky in double for the dense step (twice as slow as the LDLT at N = 180; the
fork-joins cost more than the work), eager loading of the CUDA modules (cuBLAS then loads everything: the first frame
took 0.8-1.4 s).

### Verification

- `GPURES=2` (every operation on the rows done on the device and on the host from the same state, compared, then the
  device set to the host's rows; R_01_easy 300 frames, largest difference relative to the largest entry of a row, rows
  compared up to their sign): double / single: elimination 0 / 1.2e-5 (the warp kernel; 0 / 0 with ESWARP=0), new rows
  and their reduction 1.8e-12 / 2.5e-4, the rows given up (their Gram matrices) 2.1e-12 / 5.2e-5, latent rotation 0 / 0,
  whitening (Rall'Rall against the device's Gram matrix) 9e-16 / 4e-7, to_latents 0 / 0.
- Fixed observation log (front end out of the loop), 300 frames of R_01_easy, GPU against the CPU of the same
  precision: double 1.1e-7 m (2e-9 m before `k_gemv_par`; 1e-9 m from frame 100 on), single 3.3e-4 m. Resident against
  rows on the host (GPURES=0), single: 4.4e-4 m; device rehost against the host's: 5e-5 m.
- Front end in the loop, PHPRE=1 against PHPRE=0 (single, 300 frames): positions within 0.9 mm, the counters of the
  front end equal to 0.3 % (statistics of frame 0 identical).
- `srif/regress.sh full`: PASS (46 checks; the CPU builds reproduce every stored reference exactly; GPU against CPU on
  the fixed log 7.6e-8 m in double, 3.0e-4 m in single); its GPU checks and their tolerances: the head of the script.

### Timing (R_01_easy, 600 frames, 4 CPU threads pinned to cores 4-7, images in the page cache, ms per frame mean / median / p95 / max, frame 0 excluded)

Two interleaved rounds (scripts `out/jobs/g2_final.sh`, `g2_final_v3.sh`; outputs `g2_final2.tab`, `g2_final3.tab`,
`g2_tim.out`; binaries `out/jobs/g2_bin/`: `base_*` = the first version, `v2_*`, `v3_*` = this one). The machine was
shared: load 7.5-8.3 (round 2) and 8.1-9.4 (round 3) on 16 hardware threads; the runs took cores 4-7.

| | round 2 | round 3 |
|---|---|---|
| GPU single, this version | 8.38 / 8.17 / 11.53 / 21.1 (again: 8.69 / 8.46 / 11.40 / 22.5) | 8.43 / 8.22 / 10.96 / 21.7 (again: 8.72 / 8.53 / 11.50 / 21.5) |
| GPU single, first version | 14.91 / 14.75 / 20.48 / 30.4 | 14.69 / 14.43 / 20.69 / 27.7 |
| CPU single, 4 threads | 17.47 / 17.04 / 24.19 / 51.4 | 14.45 / 14.19 / 18.60 / 31.5 |
| CPU double, 4 threads | 20.54 / 20.16 / 27.26 / 42.6 | 17.51 / 17.25 / 22.73 / 33.0 |
| GPU double, this version | 14.34 / 14.31 / 19.10 / 31.0 (PHPRE=1) | 12.31 / 12.33 / 16.34 / 25.2 |
| GPU double, first version | 21.08 / 21.02 / 27.63 / 40.2 | 20.76 / 20.57 / 28.13 / 43.1 |

The slowest frames of the single-precision runs are frames 20-27, while the start-up window shrinks from 20 raw frames
to 5 (INITSTEP): 14.4 to 21.7 ms (N = 357 columns: the dense LDLT in double 1.6 ms per solve, the device's
linearization 2.9 ms per frame, 2000 rows given up per ingestion). From frame 28 on the largest frame is 14.1 ms (five
frames above 15 ms in all, all in 20-27); frame 0 (initialization of the device's buffers and kernels) 20-24 ms.
Earlier measurement at load 6.5: 7.95 / 7.71 / 10.83 / 17.8.

Tracker (unchanged; `out/jobs/g2_trk_time.sh`, 20 s, 4 threads on cores 4-7, load about 8): R_01_easy 2.99 ms per frame
of two cameras (1.83 ms per image over the run, PNG decoding 4.2 ms per frame overlapped by the image thread), room1
2.34 ms per stereo frame; tracks identical to the CPU path's.

### What bounds the frame now

Means per frame (ms), GPU single, round 3 (`g2_final3.tab`). Of the 8.4 ms about 6 ms are serial host work; the
device works about 2.6 ms per frame (nsys, `out/jobs/g2_nsys_geo1.out`), of which the host waits about 1.4 ms.

| stage | ms | what it is |
|---|---|---|
| front end `p:photo` | 2.27 | of which waiting for the device 1.24 (`ph_jobs_k` alignments 0.16 ms per launch, 2.9 launches; `ph_pre_k` 0.19, whose epipolar traces are sequential per thread; `ph_newgeo_k` 0.09 per batch; image kernels 0.3); the host's decisions, staging and the merge of results ~0.9 |
| `b:optimize` | 2.90 | two solves per frame: layout and tables 0.74 (classes, order, uploads), linearization 1.13 (device 0.71, waited 0.18; inertial factors 0.32 meanwhile; scatter 0.14), dense LDLT in double 0.63 (N about 180), cost 0.22, step 0.16 |
| other parts of the solve | 1.15 | depth of new points `b:initdepth` 0.46, lists of raw observations `b:refs` 0.41, prediction etc. `a:pre` 0.30 |
| slide | 2.12 | new rows `g:res:ingest` 0.53 (the double Gram matrix of the rows given up, `k_gram_dense_c`, 0.2 ms: this card's double precision), latents 0.90 (elimination 0.51: 31 launches, 15 scalars), the dense block's QR 0.13, rehost 0.1, the rest bookkeeping |

API overhead (nsys): about 106 transfers and 89 launches per frame (6.4 and 5.5 us each: 1.2 ms per frame of host time
in the CUDA runtime); the solve's tables and the elimination's tables are many small uploads. The CPU work is mostly
serial: the host's 4 threads are used by the inertial factors, the depth search and the front end's merges only.

## Correctness (first version)

- Tracker `--gpu`: tracks files byte-identical to the CPU path (R_01_easy and room1, full length); estimator on them = E2.
- Front end: observation logs and trajectories identical to the CPU path in every frame (R_01_easy, room1 600 frames;
  R_01_easy full length = E2).
- Elimination: new rows are the CPU's bits; 600 frames on fixed observations: positions identical (0 m).
- Solve: per point Minv, bp, cost and the step of the points bit-identical; H within 4e-16, g within 4e-14 of the
  largest entry (summation order of the local blocks, the two products). 600 frames of R_01_easy on fixed observations
  (`OBSIN=`, front end out of the loop): positions within 1.6e-9 m (frames 0-50), 1e-11 m (50-400), 4e-6 m (400-600).
  With the front end in the loop the alignments amplify this: observation logs differ from frame 3 (1e-4 px, the print
  resolution), positions 1e-6 m by frame 42, 1 mm by frame 373. Full length, GPU=1 all stages vs E2: R_01_easy ATE
  0.076 / 0.077 m, rpe 0.35 / 0.37 %; R_04_medium 0.182 / 0.183 m, 0.49 / 0.49 %; room1 0.030 / 0.030 m; corridor1
  0.194 / 0.189 m (the CPU with SIMD=0, another rounding, gives 0.184 m).

## Timing of the first version (2026-11-23, 4 CPU threads, machine load 12-13 of 16, GPU otherwise idle; ms per frame mean / median / p95 / max)

Estimator, 600 frames (`gp_time.sh`, outputs `out/jobs/gp_time_t4*.out`):

| | R_01_easy CPU | GPU all stages | GPU solve only | room1 CPU | GPU all | GPU solve only |
|---|---|---|---|---|---|---|
| frame | 29.9 / 30.0 / 38.4 / 59 | 29.9 / 29.7 / 39.6 / 66 | 26.7 / 26.5 / 35.2 / 48 | 23.5 / 23.2 / 31.2 / 49 | 23.8 / 23.5 / 32.3 / 49 | 20.6 / 20.4 / 27.4 / 41 |
| front end `p:photo` | 5.1 | 6.9 | (CPU) | 3.9 | 6.5 | (CPU) |
| `b:linearize` | 6.6 | 3.3 | 3.3 | 5.2 | 2.5 | 2.5 |
| `b:cost` | 1.1 | 0.5 | 0.5 | 0.9 | 0.4 | 0.4 |
| `b:elim` | 2.0 | 3.1 | (CPU) | 1.4 | 2.2 | (CPU) |
| transfers (device time) | - | solve 0.09 down + 0.2 up, elim 0.30 up, photo 0.41 up / 0.09 down | | - | similar | |

Device time per frame (R_01_easy): solve kernels 2.6 ms, elimination kernel 1.2 ms, front-end kernels 2.6 ms; GPU
utilization 24 % (all stages), 12 % (solve). Memory: about 460 MB of device memory per process, almost all the CUDA
context (front end 8 MB, solve/slide buffers some tens of MB).

Tracker, 20 s (`gp_trk_time.sh`, `out/jobs/gp_trk_time_t4.out`): R_01_easy frame 10.6 -> 4.3 ms (search 9.9 -> 1.75,
detection 5.5 -> 1.2, pyramid 2.6 -> 0.55; copies 0.45 ms device time), 5.3 -> 2.5 ms per image per camera; room1
5.8 -> 2.6 ms; tracker process 350-500 MB of device memory.

Why the estimator gains little: the card does 2 double-precision operations per clock per multiprocessor (364 GFLOP/s
measured, about 1.5x four AVX2 cores at peak); every launch with synchronization costs 7 us and the solve's kernels
are short and latency-bound (one point per warp, the CPU's operation order kept); stages run synchronously between
CPU stages (GPU utilization 12-24 %). Front end and elimination are slower on the GPU at 4 threads (faster at 1 thread:
front end 24 -> 15 ms); the solve is twice as fast. Best configuration: `GPU=1 GPUSTAGES=solve` (-11 % per frame).

## Single precision (feature `f32`, 2026-11-23)

`cuda/real.h`: `real` (double, or float with `-DSRIF_F32`), `real2`, `PREC(d, s)` for constants that assume the
precision, `RL_*` for the cuBLAS / cuSOLVER routine of that precision. `est_solve.cu`, `est_slide.cu`, `photo.cu` are
written in `real` with every literal cast (`((real)0.5)`: no silent promotion to double in the float build);
`track.cu` and the throughput test of `rt.cu` keep their types. Built by the estimator's feature `f32` (`srif
--features cuda,f32`). The double build is unchanged (the regression suite's GPU comparisons give the same numbers as
before). In single precision the front-end kernels give the CPU's bits (the CPU's vector forms in single precision sum
in the order these kernels reproduce: unit tests `tests/photo.rs` pass with `--features f32`); GPU all stages against
the CPU in single precision, 300 frames of R_01_easy: positions within 0.7 mm.

Kernel times (nsys, R_01_easy 300 frames, `GPU=1` all stages, 4 threads, load 17-18 of 16 hardware threads; script
`out/jobs/mg_nsys.sh`, output `mg_nsys.out`; mean per launch, double -> single):

| kernel | launches | double | single | ratio |
|---|---|---|---|---|
| `ph_jobs_k` (front end: alignments, traces, new points) | 860 | 721 us | 203 us | 3.6 |
| `k_reduce_w` (per-point reduction of the solve, warp per point) | 599 | 778 us | 288 us | 2.7 |
| `k_elim_points` (elimination pass, thread per point) | 288 | 1054 us | 734 us | 1.4 |
| `k_tall_nt_part` (the two tall products, split-K) | 1116 | 172 us | 15.9 us | 10.8 |
| `k_gemv_cpu` (C' gy in the CPU's order) | 558 | 164 us | 99 us | 1.7 |
| `k_class_sum` | 599 | 82 us | 52 us | 1.6 |
| `k_cost_w` | 599 | 57 us | 6.1 us | 9.4 |
| host <-> device copies, total | | 377 ms | 226 ms | 1.7 |

How much of the peak reaches the kernels (the card: 364 GFLOP/s double, 16.9 TFLOP/s single). The tall products are
the only dense arithmetic: per linearization C^T XC' (kc x nlc x M, 2 kc nlc M flops) and the lower triangle of W C^T
(about kc^2 M flops), with kc = 68, nlc = 99, M = 1630 prior rows on average: 22 and 7.5 MFLOP, 14.7 MFLOP per launch
on average (products of the mean sizes, so an estimate). Double: 14.7 MFLOP in 172 us = 85 GFLOP/s, 23 % of the double
peak; single: 14.7 MFLOP in 15.9 us = 0.93 TFLOP/s, 5.5 % of the single peak. In double they are bound by the
double-precision units (a quarter of their peak with K-splits of 32 rows and a small 68 x 99 output); in single they
are too small to fill the card (68 x 99 outputs, a few thousand threads, launch and reduction overhead of the same
order as the arithmetic). The other kernels are latency-bound in both precisions (one warp or one thread per point,
the CPU's operation order, dependent chains of a few hundred operations): single precision helps them only through
the halved memory traffic and the cheaper division / square root (1.4 to 3.6 times), not through the 46 times higher
peak. The GPU is busy 22 % of the frame in double, 14 % in single (`nvidia-smi` utilization): the frame time is set
by the CPU stages around the kernels (slide: latents, row ingestion, rehosting; the inertial factors; the layout).

## Limitations

Front end: REACQ and PHRELIN not on the GPU path (refused), pattern radius <= 3, <= 6 levels. Solve: KB camera, no
lifted points, no BODYCHART / MATMARG / covariance (else the CPU solve runs). Rows on the device (GPURES): the
configurations listed under "Rows resident on the device"; at most 64 wanted observations of one point per ingestion
and 64 scalars per elimination (else the rows come to the host for that operation). Elimination with the rows on the
host (GPURES=0): one-pass case only (POL 0-2, <= 64 scalars; a void pass falls back to the CPU).
