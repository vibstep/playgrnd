#!/bin/bash
# view.sh <tag> <seq> [srif-viz options] : the viewer on the record of a run made with VIZ=1 (run.sh <tag> <seq>
# VIZ=1), with the images of that recording: the .vrs of a LaMAria recording, the mav0 folder of a TUM-VI one, of
# one in EuRoC layout, of a UZH-FPV sequence or of a flight recording (with its ground truth, where the folder has
# one). The run may still be going: the page then follows it.
# Prints the address to open (http://127.0.0.1:8808/ unless --port is given). Options go to srif-viz serve
# (--port <n>, --map-rel <x>, --map-cell <m>; viz/README.md). VIEWER=<srif-viz binary> (default <bindir>/srif-viz).
# Settings: tools/paths.sh.
[ $# -ge 2 ] || { sed -n '2,7p' "$0"; exit 2; }
tag=$1; n=$2; shift 2
S=$(cd "$(dirname "$0")" && pwd); . $S/tools/paths.sh
V=${VIEWER:-$SRIF_BINDIR/srif-viz}
[ -x $V ] || { echo "view.sh: no viewer $V (viz/README.md, \"Build\")"; exit 1; }
rec=$OUT/${n}_$tag.viz
[ -e $rec ] || { echo "view.sh: no record $rec (run.sh $tag $n VIZ=1)"; exit 1; }
if lamaria $n; then
  if [ -s $LAMD/dl/$n/$n.vrs ]; then img=(--vrs $LAMD/dl/$n/$n.vrs); else img=(--png $LAMD/$n/raw); fi
elif euroc $n; then img=(--png $EURD/$n/mav0 --gt $EURD/$n/mav0)
elif uzhfpv $n; then img=(--png $UZHD/$n/mav0); [ -s $UZHD/$n/mav0/mocap0/data.csv ] && img+=(--gt $UZHD/$n/mav0)
elif flight $n; then img=(--png $FLYD/$n/mav0); [ -s $FLYD/$n/mav0/mocap0/data.csv ] && img+=(--gt $FLYD/$n/mav0)
else img=(--png $TUMD/dataset-${n}_512_16/mav0 --gt $TUMD/dataset-${n}_512_16/mav0)
fi
exec $V serve $rec "${img[@]}" "$@"
