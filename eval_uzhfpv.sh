#!/bin/bash
# eval_uzhfpv.sh [seq|outdoor|indoor|all|test ...] [ENV=val ...] : the estimator on UZH-FPV sequences
# (https://fpv.ifi.uzh.ch), end to end. The sets (tools/paths.sh, uzhfpv_set): outdoor = the four outdoor sequences
# with public ground truth (the default), indoor = the twelve indoor ones, all = both, test = the leader board's six
# sequences, which have none. For each sequence: download and convert it when missing (get_uzhfpv.sh), make the
# tracks when missing (tracks.sh: stereo self-calibration, masks of the drone's frame), run the
# estimator with run.sh (profile profiles/uzhfpv.env) and print the leader board's measure against the ground truth
# of the dataset (srif-eval fpv: mean relative translation error in % and rotation error in deg/m over the
# sub-trajectories of 40, 60, 80, 100, 120 m, as rpg_trajectory_evaluation computes them), with the ATE. The last
# line pools the samples of all the sequences the way the leader board's overall figure does. The measure is taken
# on <out>/<seq>_<tag>.lb.txt, the trajectory in the leader board's format with the stamps of the images as
# distributed (tools/uzhfpv_submit.awk); a sequence without public ground truth is run and not
# scored.
# Results in <out>/<seq>_<tag>.{txt,lb.txt,log,sum,fpv} (tag: TAG, default rel). ENV=val arguments go to tracks.sh
# (its settings: T0, MASK, XLIVE, TRKV, ...) and to run.sh (the estimator's, and TRKV, MASK).
# Nothing is taken from later than the frame at hand. CAUSAL=0: the stereo calibration, the masks, the start and the
# end of a run from the whole recording (tracks.sh; tracks <seq>_batch_st.txt, tag default batch). A sequence whose
# tracks cannot be made as asked is left out.
S=$(cd "$(dirname "$0")" && pwd); . $S/tools/paths.sh
EVAL=${EVAL:-$SRIF_BINDIR/srif-eval}
seqs=(); kv=()
for a in "$@"; do case $a in TAG=*) TAG=${a#TAG=};; *=*) kv+=("$a");; *) seqs+=($(uzhfpv_set $a));; esac; done
for a in "${kv[@]}"; do case $a in CAUSAL=*) CAUSAL=${a#CAUSAL=};; esac; done
[ ${#seqs[@]} -eq 0 ] && seqs=($(uzhfpv_set outdoor))
tag=${TAG:-$([ "${CAUSAL:-1}" = 0 ] && echo batch || echo rel)}; args=()
for s in "${seqs[@]}"; do
  $S/get_uzhfpv.sh $s || continue
  ( for a in "${kv[@]}"; do export "$a"; done; exec $S/tracks.sh $s ) | grep -v TRACKS_END; [ ${PIPESTATUS[0]} = 0 ] || continue
  $S/run.sh $tag $s OBSLOG=/dev/null "${kv[@]}" || continue
  [ -s $UZHD/$s/groundtruth.txt ] && [ -s $OUT/${s}_$tag.lb.txt ] && args+=($UZHD/$s/groundtruth.txt $OUT/${s}_$tag.lb.txt)
done
[ ${#args[@]} -ge 4 ] && { echo; $EVAL fpv --xyzw --pairs "${args[@]}" | cut -c1-200; }
