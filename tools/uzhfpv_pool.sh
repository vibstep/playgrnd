#!/bin/bash
# uzhfpv_pool.sh <tag> [seq|outdoor|indoor|all ...] : the leader board's measure of the runs <out>/<seq>_<tag>.txt of
# UZH-FPV sequences (default: outdoor, the four outdoor sequences with public ground truth; indoor: the twelve indoor
# ones; all: the sixteen), per sequence and over all their samples. The measure is computed on the trajectory in the
# leader board's format, on the camera's clock like the ground truth (<out>/<seq>_<tag>.lb.txt, made here when
# missing; tools/uzhfpv_submit.awk). CLOCK=imu: with the estimator's own stamps (the IMU's clock) instead.
# DETAIL=1: per length, with the rotation error split into yaw and tilt.
S=$(cd "$(dirname "$0")/.." && pwd); . $S/tools/paths.sh
EVAL=${EVAL:-$SRIF_BINDIR/srif-eval}
tag=$1; shift; [ $# -eq 0 ] && set -- outdoor
tmp=; [ -n "$CLOCK" ] && { tmp=$(mktemp -d); trap 'rm -r -- "$tmp"' EXIT; }
a=()
for k in "$@"; do for s in $(uzhfpv_set $k); do
  t=$OUT/${s}_$tag.txt; [ -s $t ] && [ -s $UZHD/$s/groundtruth.txt ] || continue
  if [ -n "$tmp" ]; then l=$tmp/${s}_$tag.txt; awk -v clock=$CLOCK -f $S/tools/uzhfpv_submit.awk $UZHD/$s/times.txt $t > $l
  else l=$OUT/${s}_$tag.lb.txt; [ -s $l ] && [ ! $t -nt $l ] || awk -f $S/tools/uzhfpv_submit.awk $UZHD/$s/times.txt $t > $l; fi
  a+=($UZHD/$s/groundtruth.txt $l)
done; done
[ ${#a[@]} -ge 2 ] && $EVAL fpv --xyzw --pairs "${a[@]}" ${DETAIL:+--detail}
