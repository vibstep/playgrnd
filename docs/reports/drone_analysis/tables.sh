#!/bin/bash
# tables.sh <tag> [<base tag>] : markdown rows of the results of a tag (per sequence and pooled), with a base tag next to it
R=$(cd "$(dirname "$0")/../../.." && pwd); cd $R; . tools/paths.sh
t=$1; b=${2:-}
E=$R/target/vrs/release/srif-eval
one() { # tag seq -> "trans rot samples path"
  local o=$R/work/out/${2}_$1
  [ -s $o.txt ] || { echo "- - - -"; return; }
  [ -s $o.lb.txt ] && [ ! $o.txt -nt $o.lb.txt ] || awk -f $R/tools/uzhfpv_submit.awk $UZHD/$2/times.txt $o.txt > $o.lb.txt
  $E fpv --xyzw $UZHD/$2/groundtruth.txt $o.lb.txt 2>&1 | tail -1 | sed 's/.*path \([0-9.]*\) m | rel. translation \([0-9.]*\) % rotation \([0-9.]*\) deg\/m (\([0-9]*\) samples).*/\2 \3 \4 \1/'
}
pool() { # tag seqs... -> "trans rot samples path"
  local tg=$1; shift; local a=() s
  for s in "$@"; do one $tg $s > /dev/null; [ -s $R/work/out/${s}_$tg.lb.txt ] && a+=($UZHD/$s/groundtruth.txt $R/work/out/${s}_$tg.lb.txt); done
  [ ${#a[@]} -ge 4 ] || { echo "- - - -"; return; }
  $E fpv --xyzw --pairs "${a[@]}" 2>&1 | tail -1 | sed 's/.*path \([0-9.]*\) m | rel. translation \([0-9.]*\) % rotation \([0-9.]*\) deg\/m (\([0-9]*\) samples).*/\2 \3 \4 \1/'
}
for set in outdoor indoor; do
  for s in $(uzhfpv_set $set); do
    read tr ro n pa <<< "$(one $t $s)"; ate=$(grep -o 'ATE se3 [0-9.]*' $R/work/out/${s}_$t.sum 2>/dev/null | head -1 | sed 's/ATE se3 //')
    if [ -n "$b" ]; then read tr0 ro0 n0 pa0 <<< "$(one $b $s)"; echo "| $s | $(printf "%.0f" $pa) m | $n | $tr0 % | $ro0 deg/m | $tr % | $ro deg/m | $ate m |"
    else echo "| $s | $(printf "%.0f" $pa) m | $n | $tr % | $ro deg/m | $ate m |"; fi
  done
done
grp() { local name=$1; shift; read tr ro n pa <<< "$(pool $t "$@")"
  if [ -n "$b" ]; then read tr0 ro0 n0 pa0 <<< "$(pool $b "$@")"; echo "| **$name** | $(printf "%.0f" $pa) m | $n | $tr0 % | $ro0 deg/m | **$tr %** | **$ro deg/m** | |"
  else echo "| **$name** | $(printf "%.0f" $pa) m | $n | **$tr %** | **$ro deg/m** | |"; fi; }
grp "outdoor, all four" $(uzhfpv_set outdoor)
grp "indoor forward, all six" indoor_forward_3 indoor_forward_5 indoor_forward_6 indoor_forward_7 indoor_forward_9 indoor_forward_10
grp "indoor 45, all six" indoor_45_2 indoor_45_4 indoor_45_9 indoor_45_12 indoor_45_13 indoor_45_14
grp "indoor, all twelve" $(uzhfpv_set indoor)
grp "all sixteen" $(uzhfpv_set all)
