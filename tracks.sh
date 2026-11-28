#!/bin/bash
# tracks.sh [seq ...] : corner tracks with srif-track, the input of the estimator (run.sh).
#   LaMAria  <work>/tracks/lamaria/<seq>rsY{c0,c1,2,2ns}.txt (run.sh reads <seq>rsY2.txt: both cameras): start 0.3 s,
#            initial attitude from the IMU; images from the .vrs recording <data>/lamaria/dl/<seq>/<seq>.vrs (when
#            VRS=1, or automatically when raw/cam0/data holds no PNG file; VRS=0: the PNG files)
#   TUM-VI   <work>/tracks/tumvi/<seq>anc_st.txt (+ .klt.log): stereo KLT on the mav0 folders
# Default: every recording of the data root. Existing files are kept (delete one to make it again).
# Settings: tools/paths.sh (SRIF_DATA, SRIF_WORK, SRIF_BINDIR); THREADS (default 4); TRACKER=<srif-track binary>
# (default <bindir>/srif-track, built with the feature vrs; TV=<binary>: the one for .vrs input only).
# Runs through tools/memguard.sh.
S=$(cd "$(dirname "$0")" && pwd); . $S/tools/paths.sh
T=${TRACKER:-$SRIF_BINDIR/srif-track}
mkdir -p $TRK_LAM $TRK_TUM
if [ $# -eq 0 ]; then
  set -- $(ls $LAMD 2>/dev/null | grep -E "^(R_|sequence_)") $(ls $TUMD 2>/dev/null | sed -n 's/^dataset-\(.*\)_512_16$/\1/p')
fi
[ -x $T ] || { echo "tracks.sh: no tracker $T (README.md, \"Build\")"; exit 1; }
for s in "$@"; do
  if lamaria $s; then
    TL=$T; X=()
    V=$LAMD/dl/$s/$s.vrs
    if [ "${VRS:-}" != 0 ] && [ -s $V ] && { [ "${VRS:-}" = 1 ] || [ -z "$(find $LAMD/$s/raw/cam0/data -maxdepth 1 -name '*.png' -print -quit 2>/dev/null)" ]; }; then
      TL=${TV:-$T}; X=(--vrs $V)
    fi
    [ -s $TRK_LAM/${s}rsY2.txt ] || $G $TL lamaria $LAMD/$s/raw $TRK_LAM/${s}rsY 0.3 --threads ${THREADS:-4} "${X[@]}" 2>&1 | tail -2 | sed "s/^/$s: /" | cut -c1-200
    echo "$s: $(grep -a -c '^F ' $TRK_LAM/${s}rsY2.txt) frames"
  elif [ -d $TUMD/dataset-${s}_512_16/mav0 ]; then
    o=$TRK_TUM/${s}anc_st.txt
    # (the experiment directory: an older file name of the same tracks)
    [ $LEGACY = 1 ] && [ -s $TRK_TUM/${s}rs_st.txt ] && [ ! -e $o ] && ln $TRK_TUM/${s}rs_st.txt $o
    [ -s $o ] || $G $T klt $TUMD/dataset-${s}_512_16/mav0 $o --tumvi --stereo --t0 -4 --zero-bg --maxr 230 --mindist 22 \
      --angular 2.5 --anchor 3 --threads ${THREADS:-4} --log $TRK_TUM/${s}anc_st.klt.log 2>&1 | tail -1 | sed "s/^/$s: /" | cut -c1-200
    echo "$s: $(grep -a -c '^F ' $o) frames"
  else
    echo "$s: no such recording in $SRIF_DATA (get_lamaria.sh $s or get_tumvi.sh $s)"
  fi
done
echo TRACKS_END
