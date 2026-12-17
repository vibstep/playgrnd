#!/bin/bash
# bridge_bin.sh: (bridge.sh) stands in for the estimator binary of run.sh. run.sh calls it as `<bin> real <tracks.txt>
# - <out.txt>` in the run's environment; it runs `$BRG_BIN bridge <tracks.txt> $BRG_IN $BRG_OUT` instead and writes
# its exit status to $BRG_OUT.status.
[ "$1" = real ] && [ -n "$BRG_BIN" ] && [ -n "$BRG_IN" ] && [ -n "$BRG_OUT" ] || { echo "bridge_bin.sh: not called by bridge.sh ($*)" >&2; exit 2; }
"$BRG_BIN" bridge "$2" "$BRG_IN" "$BRG_OUT"
st=$?
echo $st > "$BRG_OUT.status"
exit $st
