#!/bin/bash
# score.sh <tag> [seq ...] : the LaMAria benchmark's own numbers (control-point score, recalls, the benchmark's
# ATE; tools/lamaria_score.py with the benchmark's code) for the runs <out>/<seq>_<tag>.txt.
# Default: the eleven training recordings with control points that are not moving platforms. A result is kept in
# <out>/<seq>_<tag>.score and not recomputed. Last line: mean score over the recordings that have one.
# The benchmark is external (README.md, "Official score"): LAMARIA_SRC = its checkout (default
# ~/vio_ref/lamaria_official/src), LAMARIA_PY = the Python of its environment (default
# ~/vio_ref/lamaria_official/venv/bin/python). Per recording it needs <data>/lamaria/<seq>/control_points.json,
# aria_calibration.json and pgt.txt (get_lamaria.sh fetches them). Its working files go to <out>/score
# (out/srif_score in this repository's experiment directory).
S=$(cd "$(dirname "$0")" && pwd); . $S/tools/paths.sh
tag=$1; shift
[ $# -eq 0 ] && set -- R_11_5cp R_12_10cp R_13_15cp sequence_1_19 sequence_1_20 sequence_2_11 sequence_2_12 sequence_3_17 sequence_3_18 sequence_4_10 sequence_4_11
export LAMARIA_SRC=${LAMARIA_SRC:-$HOME/vio_ref/lamaria_official/src}
P=${LAMARIA_PY:-$HOME/vio_ref/lamaria_official/venv/bin/python}
if [ ! -x "$P" ] || [ ! -d "$LAMARIA_SRC/lamaria" ]; then
  echo "score.sh: the official scorer is not installed (LAMARIA_PY=$P, LAMARIA_SRC=$LAMARIA_SRC): see README.md, \"Official score\""; exit 1
fi
cd $WROOT
for s in "$@"; do
  o=$OUT/${s}_$tag
  [ -s $o.txt ] || { echo "$s $tag: no trajectory"; continue; }
  [ -s $LAMD/$s/control_points.json ] || { echo "$s $tag: no control points ($LAMD/$s/control_points.json; get_lamaria.sh $s)"; continue; }
  [ -s $o.score ] || $P -I $S/tools/lamaria_score.py $s $tag=$o.txt --out $SCOREDIR --fill 2>/dev/null | grep -v "^#" > $o.score
  echo "$s $(cat $o.score)"
done | awk '{print} $3+0 == $3 && $3 == $3 {s += $3; n++} END {if (n) printf "mean score %.1f over %d\n", s / n, n}'
