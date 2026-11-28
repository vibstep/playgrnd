# LaMAria set 3 (long): our estimator and SLAM Dunk, control-point score

Set 3 is the benchmark's long challenge: the 16 test recordings sequence_3_1..3_16 and the two training recordings
sequence_3_17, sequence_3_18 of the same glasses. Below: the scores of the two training recordings, and for all
recordings which runs diverged, the motion of each recording, the durations and the run times.

Scores from the benchmark's official code (`tools/lamaria_score.py --fill`). One run per cell. Same pipeline and configurations as `report/set1_scores.md` (`tools/setn.sh`).

- **Ours**: the Rust system (`srif/run.sh`, binary `build/srif_u1`, or `build/srif_u1v` = the same + the `.vrs` image reader
  where the images were read from the `.vrs`, see Disk): reference configuration (two samples that differ only
  in rounding, `ROWCHUNKS=0` for the second) and the same with the focal lengths of both cameras as states
  (`CAL=r0t0r1t1i0i1 CALINT=f`, two samples). A run whose speed exceeds 10 m/s is marked diverged, one without
  `brk done` failed; both count as 0, as on the leaderboard.
- **SLAM Dunk**: `~/data/slam_dunk/run_lamaria.sh`, three outputs (causal VIO, VIO after its loop-closing step, batch).

## Training recordings

| recording | control points | ours ref. | ours focal | SD causal VIO | SD VIO + loops | SD batch |
|---|---:|---:|---:|---:|---:|---:|
| sequence_3_17 (training) | 27 | 19.6 / 24.5 | 33.3 / 31.4 | 25.3 | 23.9 | 87.4 |
| sequence_3_18 (training) | 24 | 27.3 / 27.3 | 38.9 / 39.3 | 26.2 | 29.6 | 88.5 |

Check on the training recordings (earlier runs of the same configurations, before this pipeline):

| recording | ours ref. now | earlier (tag E2) | ours focal now | earlier |
|---|---:|---:|---:|---:|
| sequence_3_17 | 19.6 / 24.5 | 19.6 | 33.3 / 31.4 | 33.3 |
| sequence_3_18 | 27.3 / 27.3 | 27.3 | 38.9 / 39.3 | 38.9 |

Notes on set 3:

- Our reference configuration diverged on sequence_3_11 (both samples, from the start: 34 m/s at 20 s). The focal
  configuration ran on all 16 test recordings.
  SLAM Dunk produced a trajectory on every recording.
- sequence_3_5: the left camera has 3 images missing in the recording (and in the benchmark's list); the right camera has
  them (35077 right, 35074 left images). The tracker, the estimator and SLAM Dunk (`engine/prepare.py`) all pair the right
  image to each left frame by nearest time, so the pipeline's count checks were replaced by `out/jobs/sn_paircheck.py`
  (left list = benchmark, every left image has a right image within 1 ms: largest gap 57 us).
- sequence_3_15: the download broke off at 14.5 of 17.5 GB and was resumed (`curl -C -`); the size matches.
- SLAM Dunk on a 30-minute recording: 703 s for the first one (sequence_3_17), 620-1251 s in all (0.27-0.51 of real time
  on 4 cores, against 0.46-1.87 on set 1); no run failed.

## Motion of the recordings

From our reference run's trajectory (`out/srif/<seq>_S3r.txt`, 10 Hz, gravity-aligned world): path length (3D),
net displacement start to end (horizontal), rotation about the vertical (absolute and net, full turns; `yw_lib.own_heading`,
as in `report/yaw_drift.md`, which found that our error grows with the net rotation, not with the length). The
reference run diverged on sequence_3_11: no numbers there.

| recording | duration (min) | path (m) | net displacement (m) | rotation abs. (turns) | net rotation (turns) |
|---|---:|---:|---:|---:|---:|
| sequence_3_1 | 33.4 | 1867 | 856 | 180 | +35.8 |
| sequence_3_2 | 28.5 | 1686 | 722 | 124 | +3.2 |
| sequence_3_3 | 33.9 | 1785 | 717 | 146 | -12.8 |
| sequence_3_4 | 31.5 | 1886 | 425 | 194 | +2.0 |
| sequence_3_5 | 29.2 | 1835 | 750 | 180 | -5.7 |
| sequence_3_6 | 29.8 | 1760 | 770 | 165 | +8.0 |
| sequence_3_7 | 30.6 | 1404 | 577 | 86 | -5.2 |
| sequence_3_8 | 42.8 | 2618 | 480 | 326 | -8.1 |
| sequence_3_9 | 36.4 | 2164 | 770 | 260 | -6.4 |
| sequence_3_10 | 48.0 | 2883 | 732 | 329 | +8.8 |
| sequence_3_12 | 37.3 | 2449 | 1036 | 224 | -5.8 |
| sequence_3_13 | 35.7 | 2403 | 788 | 228 | +3.0 |
| sequence_3_14 | 32.1 | 2022 | 830 | 204 | -2.6 |
| sequence_3_15 | 37.4 | 2355 | 720 | 231 | +1.5 |
| sequence_3_16 | 37.5 | 2472 | 630 | 241 | -2.9 |
| sequence_3_17 | 29.9 | 2030 | 781 | 179 | -32.7 |
| sequence_3_18 | 28.2 | 1733 | 664 | 171 | -25.5 |

## Details from the pipeline

| recording | duration (s) |
|---|---:|
| sequence_3_1 | 2005 |
| sequence_3_2 | 1713 |
| sequence_3_3 | 2032 |
| sequence_3_4 | 1888 |
| sequence_3_5 | 1755 |
| sequence_3_6 | 1787 |
| sequence_3_7 | 1837 |
| sequence_3_8 | 2570 |
| sequence_3_9 | 2186 |
| sequence_3_10 | 2880 |
| sequence_3_11 | 2439 |
| sequence_3_12 | 2237 |
| sequence_3_13 | 2142 |
| sequence_3_14 | 1924 |
| sequence_3_15 | 2243 |
| sequence_3_16 | 2252 |
| sequence_3_17 (training) | 1792 |
| sequence_3_18 (training) | 1694 |

Diverged or failed runs of ours (first logged frame, every 200 frames of the 10 Hz estimator, with |v| > 10 m/s):

- sequence_3_11 S3r: diverged; first at frame 200 of 24383 (t = 20 s, |v| 34.7 m/s), max |v| 1176 m/s
- sequence_3_11 S3r2: diverged; first at frame 200 of 24383 (t = 20 s, |v| 33.7 m/s), max |v| 1147 m/s

SLAM Dunk run time (wall clock, 4 cores, `full` configuration):

| recording | duration (s) | wall (s) | wall / duration | rc |
|---|---:|---:|---:|---:|
| sequence_3_1 | 2005 | 620 | 0.31 | 0 |
| sequence_3_2 | 1713 | 748 | 0.44 | 0 |
| sequence_3_3 | 2032 | 830 | 0.41 | 0 |
| sequence_3_4 | 1888 | 747 | 0.40 | 0 |
| sequence_3_5 | 1755 | 733 | 0.42 | 0 |
| sequence_3_6 | 1787 | 752 | 0.42 | 0 |
| sequence_3_7 | 1837 | 718 | 0.39 | 0 |
| sequence_3_8 | 2570 | 1093 | 0.43 | 0 |
| sequence_3_9 | 2186 | 754 | 0.34 | 0 |
| sequence_3_10 | 2880 | 774 | 0.27 | 0 |
| sequence_3_11 | 2439 | 1251 | 0.51 | 0 |
| sequence_3_12 | 2237 | 779 | 0.35 | 0 |
| sequence_3_13 | 2142 | 1044 | 0.49 | 0 |
| sequence_3_14 | 1924 | 779 | 0.40 | 0 |
| sequence_3_15 | 2243 | 938 | 0.42 | 0 |
| sequence_3_16 | 2252 | 703 | 0.31 | 0 |
| sequence_3_17 (training) | 1792 | 703 | 0.39 | 0 |
| sequence_3_18 (training) | 1694 | 639 | 0.38 | 0 |


## Disk

Image folders (`raw/cam0/data`, `raw/cam1/data`) deleted by the pipeline (`out/jobs/s3_state/imgdel.log`):

    2026-11-24 07:18:59 sequence_1_13: images raw/cam0/data, raw/cam1/data deleted (free before 63 GB, after 71 GB) (images of set 1 freed before set 3)
    2026-11-24 07:19:01 sequence_1_14: images raw/cam0/data, raw/cam1/data deleted (free before 71 GB, after 79 GB) (images of set 1 freed before set 3)
    2026-11-24 07:19:02 sequence_1_15: images raw/cam0/data, raw/cam1/data deleted (free before 79 GB, after 87 GB) (images of set 1 freed before set 3)
    2026-11-24 07:19:03 sequence_1_16: images raw/cam0/data, raw/cam1/data deleted (free before 87 GB, after 94 GB) (images of set 1 freed before set 3)
    2026-11-24 07:19:05 sequence_1_17: images raw/cam0/data, raw/cam1/data deleted (free before 94 GB, after 101 GB) (images of set 1 freed before set 3)
    2026-11-24 07:19:05 sequence_1_18: images raw/cam0/data, raw/cam1/data deleted (free before 101 GB, after 104 GB) (images of set 1 freed before set 3)
    2026-11-24 08:17:47 sequence_1_10: images raw/cam0/data, raw/cam1/data deleted (free before 65 GB, after 73 GB) (for space: needed 88 GB before downloading sequence_3_2)
    2026-11-24 09:12:55 sequence_3_1: images raw/cam0/data, raw/cam1/data deleted (free before 50 GB, after 62 GB) (for space: needed 91 GB before downloading sequence_3_3)
    2026-11-24 10:29:43 sequence_3_2: images raw/cam0/data, raw/cam1/data deleted (free before 41 GB, after 52 GB) (for space: needed 89 GB before downloading sequence_3_3)
    2026-11-24 14:15:04 sequence_3_10: images raw/cam0/data, raw/cam1/data deleted (free before 51 GB, after 71 GB) (for space: needed 61 GB before downloading sequence_3_3)
    2026-11-24 16:08:44 sequence_3_3: images raw/cam0/data, raw/cam1/data deleted (free before 47 GB, after 47 GB) (for space: needed 63 GB before downloading sequence_3_15)

Images: sequence_3_1, sequence_3_2, sequence_3_10 were converted to PNG (`raw/cam*/data`) and their `.vrs` deleted after conversion and
extraction; from sequence_3_3 on (sequence_3_3, sequence_3_4, sequence_3_5, sequence_3_6, sequence_3_7, sequence_3_8, sequence_3_9, sequence_3_11, sequence_3_12, sequence_3_13, sequence_3_14, sequence_3_15, sequence_3_16) the tracker and the estimator read the images from the `.vrs`
(`tools/lamaria_vrs.py --no-images`, `srif-track --vrs`, estimator `build/srif_u1v` = `srif_u1` + the reader, PHVRS;
pixel-, track- and trajectory-identical to the PNG route), and the `.vrs` was deleted once the recording was done.
SLAM Dunk's extraction of a test recording was deleted after its run; the observation logs (`.obs`) of all runs except S3r.
From 2026-11-24 16:30 the `.vrs` and SLAM Dunk's extraction of the recordings still to come (sequence_3_4, sequence_3_5, sequence_3_6, sequence_3_7, sequence_3_9, sequence_3_11, sequence_3_12, sequence_3_13, sequence_3_14, sequence_3_15, sequence_3_16)
were on `<external disk>/srif_set3/{dl,rec}/<seq>`, reached through the symlinks `<data>/lamaria/dl/<seq>` and
`<data>/slam_dunk/rec_lamaria/<seq>` (the extraction tool writes the external-disk folder itself, then the link is made);
space counted there with a reserve of 40 GB. Both were deleted as above; only the `.vrs.done` markers remain there.
Training recordings: data, `.vrs` and the new SLAM Dunk extractions kept.

## Commands

    tools/setn.sh 3 <step> <seq>             # get, conv, extract, dropvrs, tracks, est <tag>, sd <cores>, score, freeimg, makespace, status
    bash out/jobs/sn_start.sh 3 get conv est est2 sd 8-11 score   # the lanes (out/jobs/sn_lanes.sh; state in out/jobs/s3_state)
    python3 -I out/jobs/sn_report.py $(pwd) 3 > out/jobs/s3_report.out
    PATH=$HOME/vio_ref/pybin:$PATH python3 -I out/jobs/sn_final.py 3   # this file
