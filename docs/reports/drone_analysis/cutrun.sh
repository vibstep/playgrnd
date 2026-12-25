#!/bin/bash
# cutrun.sh "<tag> ENV=val ..." "<tag> ENV=val ..." : two estimator runs on the first 106 s of masala_100_4, then the summary
S=$(cd "$(dirname "$0")" && pwd); cd "$S/../../.."; O=$PWD/work/out; F=${SRIF_DATA:-$HOME/data}/flight; tags=
for spec in "$@"; do set -- $spec; tag=$1; shift; tags="$tags $tag"
  ( OMP_NUM_THREADS=2 nohup ./run.sh $tag masala_100_4 TRKV=_c106 STATELOG=$O/masala_100_4_$tag.states VERGCOV=1 CALCOVN=16 "$@" > work/logs/masala_100_4_$tag.out 2>&1 & )
done
sleep 30; until [ "$(pgrep -x srif | wc -l)" -eq 0 ]; do sleep 10; done; sleep 3
for t in $tags; do cat work/logs/masala_100_4_$t.out | cut -c1-175; done
python3 -I -B $S/cut_sum.py $F/masala_100_4/mav0/mocap0/data.csv work/tracks/flight/masala_100_4_c106_st.txt $tags
