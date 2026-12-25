#!/bin/bash
# eval_lamaria.sh [seq ...] [ENV=val ...] : the estimator on LaMAria recordings, end to end (default: R_01_easy).
# For each recording: download and prepare it when missing (get_lamaria.sh), make the tracks when missing
# (tracks.sh), run the estimator with run.sh's default (the Aria profile profiles/aria.env: with the
#   RGB camera and the SIFT tracker inside the filter; label maps when SRIF_SEM is set), and print
#   - the trajectory error against the pseudo ground truth (srif-eval ate: ATE after SE3, yaw-only and Sim3
#     alignment, the scale, the drift at the end) and the error per 5 s window (srif-eval rpe);
#   - on the recordings with control points (R_11_5cp, R_12_10cp, R_13_15cp, sequence_*), the benchmark's own
#     control-point score through score.sh when the official scorer is installed (README.md, "Official score"),
#     else a line saying how to install it.
# Results in <out>/<seq>_<tag>.{txt,log,sum,rpe,obs,score} (tag: TAG, default rel). ENV=val arguments go to run.sh
# (MAXF=600, PROFILE=aria_v3, OMP_NUM_THREADS=8, ...). Settings: tools/paths.sh.
S=$(cd "$(dirname "$0")" && pwd); . $S/tools/paths.sh
seqs=(); kv=()
for a in "$@"; do case $a in *=*) kv+=("$a");; *) seqs+=("$a");; esac; done
[ ${#seqs[@]} -eq 0 ] && seqs=(R_01_easy)
tag=${TAG:-rel}
P=${LAMARIA_PY:-$HOME/vio_ref/lamaria_official/venv/bin/python}; SRC=${LAMARIA_SRC:-$HOME/vio_ref/lamaria_official/src}
for s in "${seqs[@]}"; do
  $S/get_lamaria.sh $s || continue
  $S/tracks.sh $s | grep -v TRACKS_END
  $S/run.sh $tag $s "${kv[@]}" || continue
  o=$OUT/${s}_$tag
  echo "$s: $(sed 's/^[^ ]* *//' $o.sum)"
  echo "$s: error per 5 s window: $(cat $o.rpe)"
  if [ -s $LAMD/$s/control_points.json ]; then
    if [ -x "$P" ] && [ -d "$SRC/lamaria" ]; then
      rm -f $o.score
      $S/score.sh $tag $s | head -1 | awk '{printf "%s: official control-point score %s %% (CP@1m %s %%, pose recall @1m %s %% @5m %s %%, ATE %s m)\n", $1, $3, $4, $5, $6, $7}'
    else
      echo "$s: control points present; for the official score install the benchmark's scorer (README.md, \"Official score\"; LAMARIA_SRC, LAMARIA_PY) and run: srif/score.sh $tag $s"
    fi
  fi
done
