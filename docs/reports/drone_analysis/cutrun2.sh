#!/bin/bash
# cutrun2.sh <seq> <ground m> "<tag> ENV=val ..." "<tag> ENV=val ..." : two estimator runs on the first 1700 frames, then the table
S=$(cd "$(dirname "$0")" && pwd); cd "$S/../../.."; O=$PWD/work/out; F=${SRIF_DATA:-$HOME/data}/flight; seq=$1; gr=$2; shift 2; a=
for spec in "$@"; do set -- $spec; tag=$1; shift; a="$a $tag=work/out/${seq}_$tag.txt,work/out/${seq}_$tag.states"
  ( OMP_NUM_THREADS=2 nohup ./run.sh $tag $seq TRKV=_c106 STATELOG=$O/${seq}_$tag.states "$@" > work/logs/${seq}_$tag.out 2>&1 & )
done
sleep 30; until [ "$(pgrep -x srif | wc -l)" -eq 0 ]; do sleep 10; done; sleep 3
for spec in "$@"; do set -- $spec; cat work/logs/${seq}_$1.out | cut -c1-200; done
TRACKS=work/tracks/flight/${seq}_c106_st.txt python3 -I -B $S/climb.py $F/$seq/mav0/mocap0/data.csv $gr 5 104 $a | awk 'NR<10 || NR%2==0'
