#!/bin/bash
# eval_tumvi.sh [seq ...] [ENV=val ...] : the estimator on TUM-VI sequences, end to end (default: room1).
# For each sequence: download it when missing (get_tumvi.sh), make the tracks when missing (tracks.sh), run the
# estimator with run.sh's default (no device profile on TUM-VI) and print the trajectory error against the motion
# capture of the dataset (srif-eval ate: ATE after SE3, yaw-only and Sim3 alignment, the scale, the drift at the end).
# Results in <out>/<seq>_<tag>.{txt,log,sum,obs} (tag: TAG, default rel). ENV=val arguments go to run.sh (MAXF=600,
# OMP_NUM_THREADS=8, ...). Settings: tools/paths.sh.
S=$(cd "$(dirname "$0")" && pwd); . $S/tools/paths.sh
seqs=(); kv=()
for a in "$@"; do case $a in *=*) kv+=("$a");; *) seqs+=("$a");; esac; done
[ ${#seqs[@]} -eq 0 ] && seqs=(room1)
tag=${TAG:-rel}
for s in "${seqs[@]}"; do
  $S/get_tumvi.sh $s || continue
  $S/tracks.sh $s | grep -v TRACKS_END
  $S/run.sh $tag $s "${kv[@]}" || continue
  echo "$s: $(sed 's/^[^ ]* *//' $OUT/${s}_$tag.sum)"
done
