#!/bin/bash
# bridge.sh <tag> <seq> [KEY=value ...] : `srif bridge` (core/README.md, "Bridging the gaps of a run") on the trajectory
# <out>/<seq>_<tag>.txt of a run of run.sh, in exactly the environment that run.sh gives the run: run.sh itself does the
# setting up (the same profile, the same defaults, the same KEY=value arguments), with tools/bridge_bin.sh in place of
# the estimator binary, the evaluation off, and its output directory a temporary one (nothing of the run is written).
# Give the run's own KEY=value arguments (BIN, OMP_NUM_THREADS, ... and the model keys) and the same SRIF_OUT,
# SRIF_DATA, SRIF_SEM, SRIF_SEMDELAY as the run. Neither images nor label maps are read.
# Keys of the bridge (arguments or environment):
#   BIN=<file>        the binary that runs `srif bridge` (default <bindir>/srif, tools/paths.sh)
#   BRGIN=<file>      the trajectory (default <out>/<seq>_<tag>.txt; its segments: <file>.seg)
#   BRGOUT=<file>     the joined trajectory (default <out>/<seq>_<tag>_bridge.txt), with <file>.brg and the printed
#                     report <file>.log
#   BRGCDELAY BRGBBACK BRGDROP BRGDROPLEN BRGCAL BRGCALTAB BRGCALCOL BRGITER BRGMAXIT BRGTOL BRGSEG: core/README.md
# Memory: as run.sh (tools/memguard.sh, MEMCAP).
S=$(cd "$(dirname "$0")" && pwd); . $S/tools/paths.sh
[ $# -ge 2 ] || { sed -n '2,16p' "$0"; exit 2; }
tag=$1; seq=$2; shift 2
bin=$SRIF_BINDIR/srif; in=${BRGIN:-$OUT/${seq}_$tag.txt}; out=${BRGOUT:-$OUT/${seq}_${tag}_bridge.txt}
for a in "$@"; do case $a in BIN=*) bin=${a#*=};; BRGIN=*) in=${a#*=};; BRGOUT=*) out=${a#*=};; esac; done
in=$(realpath -m "$in"); out=$(realpath -m "$out"); bin=$(realpath -m "$bin")
[ -s "$in" ] || { echo "bridge.sh: no trajectory $in"; exit 1; }
[ -x "$bin" ] || { echo "bridge.sh: no binary $bin"; exit 1; }
mkdir -p "$(dirname "$out")"
tmp=$(mktemp -d "$(dirname "$out")/.bridge.XXXXXX") || exit 1
rm -f "$out.status"
BRG_BIN=$bin BRG_IN=$in BRG_OUT=$out SRIF_OUT=$tmp $S/run.sh $tag $seq "$@" BIN=$S/tools/bridge_bin.sh EVAL=true > $tmp/run.out 2>&1
st=$(cat "$out.status" 2>/dev/null || echo 1); rm -f "$out.status"
{ grep -a '^run_profile' $tmp/run.out; cat $tmp/${seq}_$tag.log 2>/dev/null; } > "$out.log"
grep -a -v '^run_profile\|^'"$seq $tag"': ' $tmp/run.out >> "$out.log"
rm -rf "$tmp"
echo "$seq $tag bridge (exit $st): $(grep -a '^bridge: .* bridges;' "$out.log" | tail -1)"
exit $st
