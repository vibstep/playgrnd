# LaMAria set 1 (short): our estimator and SLAM Dunk, control-point score

Set 1 is the benchmark's short challenge: the 18 test recordings sequence_1_1..1_18 and the two training recordings
sequence_1_19, sequence_1_20 of the same glasses. Below: the scores of the two training recordings, and for all
recordings the durations and which runs diverged.

Scores from the benchmark's official code (`tools/lamaria_score.py --fill`). One run per cell.

- **Ours**: the Rust system (`srif/run.sh`, binary `build/srif_u1`): reference configuration (two samples that differ only
  in rounding) and the same with the focal lengths of both cameras as states (`CAL=r0t0r1t1i0i1 CALINT=f`, two samples).
  A run that diverged counts as 0, as on the leaderboard.
- **SLAM Dunk**: `~/data/slam_dunk/run_lamaria.sh`, three outputs (causal VIO, VIO after its loop-closing step, batch).

## Training recordings

| recording | control points | ours ref. | ours focal | SD causal VIO | SD VIO + loops | SD batch |
|---|---:|---:|---:|---:|---:|---:|
| sequence_1_19 (training) | 14 | 80.9 / 81.4 | 97.1 / 95.4 | 44.2 | 48.5 | 94.5 |
| sequence_1_20 (training) | 13 | 85.7 / 91.0 | 75.1 / 74.4 | 34.1 | 33.8 | 91.1 |

## All 20 recordings: duration, diverged runs

| recording | duration (s) | ours ref. (#1 / #2) | ours focal (#1 / #2) |
|---|---:|---|---|
| sequence_1_1 | 958 | ran | ran |
| sequence_1_2 | 1317 | ran | ran |
| sequence_1_3 | 1078 | ran | ran |
| sequence_1_4 | 1427 | ran | diverged / diverged |
| sequence_1_5 | 906 | ran | ran |
| sequence_1_6 | 1112 | ran | ran |
| sequence_1_7 | 1150 | ran | ran |
| sequence_1_8 | 1075 | ran | diverged / diverged |
| sequence_1_9 | 1015 | ran | ran |
| sequence_1_10 | 1192 | diverged / diverged | diverged / diverged |
| sequence_1_11 | 749 | ran | ran |
| sequence_1_12 | 1140 | ran | ran |
| sequence_1_13 | 1284 | ran | ran |
| sequence_1_14 | 1203 | ran | ran |
| sequence_1_15 | 1120 | ran | ran |
| sequence_1_16 | 1149 | ran | ran |
| sequence_1_17 | 1103 | ran | ran |
| sequence_1_18 | 336 | ran | ran |
| sequence_1_19 (training) | 918 | ran | ran |
| sequence_1_20 (training) | 1013 | ran | ran |

Diverged runs (all at the start: the speed is 14-24 m/s after 20 s): the reference on sequence_1_10 (both samples); the
focal states on sequence_1_4, sequence_1_8 and sequence_1_10 (both samples each). SLAM Dunk produced a
trajectory on every recording.

SLAM Dunk run time (wall clock, 4 cores, `full` configuration):

| recording | duration (s) | wall (s) | wall / duration | rc |
|---|---:|---:|---:|---:|
| sequence_1_1 | 958 | 768 | 0.80 | 0 |
| sequence_1_2 | 1317 | 609 | 0.46 | 0 |
| sequence_1_3 | 1078 | 717 | 0.67 | 0 |
| sequence_1_4 | 1427 | 816 | 0.57 | 0 |
| sequence_1_5 | 906 | 1367 | 1.51 | 0 |
| sequence_1_6 | 1112 | 943 | 0.85 | 0 |
| sequence_1_7 | 1150 | 756 | 0.66 | 0 |
| sequence_1_8 | 1075 | 709 | 0.66 | 0 |
| sequence_1_9 | 1015 | 729 | 0.72 | 0 |
| sequence_1_10 | 1192 | 867 | 0.73 | 0 |
| sequence_1_11 | 749 | 739 | 0.99 | 0 |
| sequence_1_12 | 1140 | 1016 | 0.89 | 0 |
| sequence_1_13 | 1284 | 764 | 0.60 | 0 |
| sequence_1_14 | 1203 | 613 | 0.51 | 0 |
| sequence_1_15 | 1120 | 680 | 0.61 | 0 |
| sequence_1_16 | 1149 | 649 | 0.56 | 0 |
| sequence_1_17 | 1103 | 684 | 0.62 | 0 |
| sequence_1_18 | 336 | 279 | 0.83 | 0 |
| sequence_1_19 (earlier run, reused) | 918 | 845 | 0.92 | 0 |
| sequence_1_20 (earlier run, reused) | 1013 | 1897 | 1.87 | 0 |


## Commands

    tools/set1.sh <step> <seq>           # get, conv, extract, dropvrs, tracks, est <tag>, sd <cores>, score, status
    bash out/jobs/s1_lanes.sh <lane>     # workers: get, conv, est, sd <cores>, score (state in out/jobs/s1_state)
    python3 -I out/jobs/s1_report.py $(pwd) > out/jobs/s1_report.out; python3 out/jobs/s1_final.py   # this file
