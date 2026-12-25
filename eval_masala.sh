#!/bin/bash
# eval_masala.sh [rec ...] [ENV=val ...] : the estimator on recordings of the FGI Masala drone data set, end to end
# (default: 40_4 60_4 100_4, the three this folder was run on; a drone at 40 to 100 m above the ground, the stereo
# pair looking down). For each recording: convert it when missing (get_masala.sh; the files of the data set are
# taken by hand, see there), make the tracks when missing (tracks.sh), run the estimator with run.sh and the
# settings of the recording's flight.env (the cameras' rotations as states, the sensor's inertial noise) and print
# the position error against the ground truth of the data set (srif-eval ate --gap 1: ATE after SE3, yaw-only and
# Sim3 alignment, the scale, the drift at the end).
# Results in <out>/masala_<rec>_<tag>.{txt,log,sum} (tag: TAG, default rel). ENV=val arguments go to run.sh.
# What the recordings needed and the figures to expect: docs/reports/uzhfpv_flight_summary.md.
S=$(cd "$(dirname "$0")" && pwd); . $S/tools/paths.sh
recs=(); kv=()
for a in "$@"; do case $a in TAG=*) TAG=${a#TAG=};; *=*) kv+=("$a");; *) recs+=("$a");; esac; done
[ ${#recs[@]} -eq 0 ] && recs=(40_4 60_4 100_4)
tag=${TAG:-rel}
for r in "${recs[@]}"; do
  $S/get_masala.sh $r || continue
  $S/tracks.sh masala_$r | grep -v TRACKS_END
  $S/run.sh $tag masala_$r OBSLOG=/dev/null "${kv[@]}"
done
