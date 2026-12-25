#!/bin/bash
# cmp.sh <tag> <seq> ... : relative error, yaw drift against the ground-truth positions, local scale, ba_z trace of runs
S=$(cd "$(dirname "$0")" && pwd); R=$(cd "$S/../../.." && pwd); D=${SRIF_DATA:-$HOME/data}/uzhfpv
t=$1; shift
for s in "$@"; do
  o=$R/work/out/${s}_$t; [ -s $o.txt ] || continue
  [ -s $o.lb.txt ] || awk -f $R/tools/uzhfpv_submit.awk $D/$s/times.txt $o.txt > $o.lb.txt
  e=$($R/target/vrs/release/srif-eval fpv --xyzw $D/$s/groundtruth.txt $o.lb.txt 2>&1 | tail -1 | grep -o 'rel. translation [0-9.]* % rotation [0-9.]*' | sed 's/rel. translation //; s/ rotation//')
  y=$(python3 -I $S/posyaw.py $D/$s $o.txt 10 | tail -1 | sed 's/slopes: positions //; s/ mrad.s, attitudes.*//')
  c=$(python3 -I $S/poslag.py $D/$s $o.txt 10 | tail -1 | sed 's/.*mean scale //')
  b=$(awk 'NR==1{t0=$1} {u=$1-t0; if (u >= k) {printf "%+.2f ", $14; k += 6}}' $o.txt)
  echo "$s $t: $e | yaw drift $y mrad/s | scale $c | ba_z every 6 s: $b"
done
