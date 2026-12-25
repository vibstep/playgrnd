#!/bin/bash
# tracks.sh [seq ...] : corner tracks with srif-track, the input of the estimator (run.sh).
#   LaMAria  <work>/tracks/lamaria/<seq>rsY{c0,c1,2,2ns}.txt (run.sh reads <seq>rsY2.txt: both cameras): start 0.3 s,
#            initial attitude from the IMU; images from the .vrs recording <data>/lamaria/dl/<seq>/<seq>.vrs (when
#            VRS=1, or automatically when raw/cam0/data holds no PNG file; VRS=0: the PNG files)
#   TUM-VI   <work>/tracks/tumvi/<seq>anc_st.txt (+ .klt.log): stereo KLT on the mav0 folders
#   EuRoC    <work>/tracks/euroc/<seq>_st.txt (+ .klt.log) and <seq>_cal.txt, the camera models for the estimator
#            (a recording in <data>/euroc/<seq>/mav0: EuRoC layout, pinhole cameras with radial-tangential
#            distortion in cam<k>/sensor.yaml)
#   UZH-FPV  <work>/tracks/uzhfpv/<seq>_st.txt (+ .klt.log): stereo KLT on the mav0 folder made by get_uzhfpv.sh;
#            every image is a frame (30 Hz; STEP=<n>: every n-th), image circle MAXR (default 330 px). Nothing is
#            taken from later than the frame at hand: the frames run from 1.2 s after the first image (T0=<s>:
#            another time; initial attitude and gyroscope bias from the second before) to the end of the recording
#            (END=all), the second camera's rotation against the first follows the cross-camera matches seen so far
#            (XLIVE=1, --xcal-live), and the masks of the drone's own frame are the ones known while the recording
#            runs (MASK=live: <seq>_masklive0.txt, _masklive1.txt and the masks they list).
#            CAUSAL=0: all four from the whole recording, tracks <seq>_batch_st.txt: from the quietest second among
#            the first 4 s (where the drone stands before it is carried to the start) to the landing, found from the
#            inertial samples (tools/uzhfpv_takeoff.awk); the rotation refined from 200 images before the tracking
#            (--xcal; XCAL=0: as calibrated); the masks from 300 images (<seq>_mask0.png, _mask1.png).
#            Each of the four can be given alone (XLIVE=0, MASK=1, T0=<s>, END=landing). MASK=0: no masks.
#            FLIGHT=1: only the flight, from the end of the last second at rest before the take-off; DUR=<s>: only
#            that long; MINDIST=<px>, NFEAT=<n>: the tracker's --mindist (22), --nfeat.
#            TRKV=<variant> names another file <seq><variant>_st.txt.
#            The settings a tracks file was made with are kept next to it (<seq>..._st.cfg): a file made with other
#            settings than the ones asked for is not taken for them (exit code 1; delete it or name another, TRKV).
# Default: every recording of the data root. Existing files are kept (delete one to make it again).
# Settings: tools/paths.sh (SRIF_DATA, SRIF_WORK, SRIF_BINDIR); THREADS (default 4); TRACKER=<srif-track binary>
# (default <bindir>/srif-track, built with the feature vrs; TV=<binary>: the one for .vrs input only).
# Runs through tools/memguard.sh.
S=$(cd "$(dirname "$0")" && pwd); . $S/tools/paths.sh
T=${TRACKER:-$SRIF_BINDIR/srif-track}
mkdir -p $TRK_LAM $TRK_TUM $TRK_EUR
rc=0
if [ $# -eq 0 ]; then
  set -- $(ls $LAMD 2>/dev/null | grep -E "^(R_|sequence_)") $(ls $TUMD 2>/dev/null | sed -n 's/^dataset-\(.*\)_512_16$/\1/p') $(for d in $EURD/*/mav0; do [ -d $d ] && basename $(dirname $d); done) $(ls $UZHD 2>/dev/null | grep -E "^(indoor|outdoor)_(forward|45)_[0-9]+$")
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
  elif euroc $s; then
    o=$TRK_EUR/${s}_st.txt
    [ -s $TRK_EUR/${s}_cal.txt ] || eurocal $EURD/$s/mav0 > $TRK_EUR/${s}_cal.txt || { echo "$s: no camera model in $EURD/$s/mav0/cam<k>/sensor.yaml"; rm -f $TRK_EUR/${s}_cal.txt; continue; }
    # (frames at about 10 Hz: every second image of a 20 Hz camera, every image of a 10 Hz one; EUROC_STEP overrides)
    step=${EUROC_STEP:-$(awk '{ sub(/#.*/, "") } /^rate_hz:/ { r = int($2 / 10 + 0.5) } END { print r < 1 ? 1 : r }' $EURD/$s/mav0/cam0/sensor.yaml)}
    [ -s $o ] || $G $T klt $EURD/$s/mav0 $o --euroc --stereo --t0 ${EUROC_T0:--4} --step $step --mindist 22 \
      --angular 2.5 --anchor 3 --threads ${THREADS:-4} --log $TRK_EUR/${s}_st.klt.log 2>&1 | tail -1 | sed "s/^/$s: /" | cut -c1-200
    echo "$s: $(grep -a -c '^F ' $o) frames"
  elif uzhfpv $s; then
    # (the default: nothing is taken from later than the frame at hand; CAUSAL=0: stereo rotation, masks, first and
    # last frame from the whole recording, the tracks <seq>_batch_st.txt)
    if [ "${CAUSAL:-1}" != 0 ]; then
      XLIVE=${XLIVE:-1}; MASK=${MASK:-live}; END=${END:-all}; [ "${FLIGHT:-}" = 1 ] || T0=${T0:-1.2}
    else TRKV=${TRKV:-_batch}; fi
    mkdir -p $TRK_UZH; o=$TRK_UZH/${s}${TRKV:-}_st.txt
    # the drone's own frame in the two cameras' images (srif-track mask): no corner there, and run.sh gives the masks
    # to the photometric front end (PHMASK)
    mk=$TRK_UZH/${s}_mask
    cfg="T0=${T0:-} DUR=${DUR:-} END=${END:-} FLIGHT=${FLIGHT:-} STEP=${STEP:-1} MAXR=${MAXR:-330} MINDIST=${MINDIST:-22} NFEAT=${NFEAT:-} XLIVE=${XLIVE:-0} XCAL=${XCAL:-200} MASK=${MASK:-1}"
    if [ -s $o ] && [ -s ${o%.txt}.cfg ] && [ "$(cat ${o%.txt}.cfg)" != "$cfg" ]; then
      echo "$s: $o was made with other settings: delete it, or name another file with TRKV=<variant>"
      echo "$s:   made with  $(cat ${o%.txt}.cfg)"; echo "$s:   asked for  $cfg"; rc=1; continue
    fi
    if [ "${MASK:-1}" = 0 ]; then mopt=
    elif [ "${MASK:-1}" = live ]; then
      # (MASK=live) the masks as they are known while the recording runs: per camera a list of masks with the times
      # from which they hold, made from the images up to each time
      for c in 0 1; do
        [ -s ${mk}live$c.txt ] || $G $T mask $UZHD/$s/mav0 ${mk}live$c.txt --live --cam cam$c --threads ${THREADS:-4} 2>&1 | tail -1 | sed "s/^/$s: masks, /"
      done
      mopt="--mask ${mk}live0.txt,${mk}live1.txt"
    else
      for c in 0 1; do
        [ -s $mk$c.png ] || $G $T mask $UZHD/$s/mav0 $mk$c.png --cam cam$c --threads ${THREADS:-4} 2>&1 | tail -1 | sed "s/^/$s: mask, /"
      done
      mopt=$([ -s ${mk}0.png ] && [ -s ${mk}1.png ] && echo --mask ${mk}0.png,${mk}1.png)
    fi
    if [ ! -s $o ]; then
      t0=${T0:--4}; dur=${DUR:-}
      # (END=all: to the end of the recording, unless DUR says how long)
      [ "${END:-}" = all ] && [ -z "$dur" ] && dur=1e9
      # the flight from the inertial samples: the end of the last second at rest before the take-off, the take-off,
      # the landing (seconds after the first inertial sample; `off` brings them to seconds after the first image)
      read -r r tk ld <<< "$(awk -f $S/tools/uzhfpv_takeoff.awk $UZHD/$s/mav0/imu0/data.csv)"
      if [ -n "$r" ]; then
        off=$(awk -F, 'FNR == 2 && !a {a = $1; next} FNR == 2 {printf "%.3f", (a - $1) * 1e-9; exit}' $UZHD/$s/mav0/imu0/data.csv $UZHD/$s/mav0/cam0/data.csv)
        if [ -z "${T0:-}" ] && [ "${FLIGHT:-}" = 1 ]; then
          t0=$(awk -v r=$r -v o=$off 'BEGIN {printf "%.3f", r + o}')
          [ -n "$dur" ] || dur=$(awk -v r=$r -v l=$ld 'BEGIN {printf "%.2f", l - r + 0.5}')
        elif [ -z "${T0:-}" ] && [ -z "$dur" ]; then
          # (the tracker counts --dur from its first frame, the quietest second of the first four: the run ends 0.5 s
          # after the landing plus the 1 to 4 s that the first frame is after the first image; 1.1 to 3.4 s on the
          # sixteen sequences with ground truth)
          dur=$(awk -v l=$ld -v o=$off 'BEGIN {printf "%.2f", l + o + 0.5}')
        elif [ -z "$dur" ] && [ "${END:-}" != all ]; then
          # (T0 given: to 0.5 s after the landing)
          dur=$(awk -v l=$ld -v o=$off -v t=$T0 'BEGIN {printf "%.2f", l + o + 0.5 - t}')
        fi
      elif [ "${FLIGHT:-}" = 1 ]; then
        echo "$s: FLIGHT=1: no rest before a flight found in the inertial samples"; rc=1; continue
      fi
      $G $T klt $UZHD/$s/mav0 $o --tumvi --stereo --t0 $t0 ${dur:+--dur $dur} --maxr ${MAXR:-330} --mindist ${MINDIST:-22} \
        --angular 2.5 --anchor 3 --step ${STEP:-1} ${NFEAT:+--nfeat $NFEAT} $([ "${XLIVE:-0}" = 1 ] && echo --xcal-live || echo --xcal ${XCAL:-200}) $mopt --threads ${THREADS:-4} --log ${o%.txt}.klt.log 2>&1 | tail -1 | sed "s/^/$s: /" | cut -c1-200
        grep -a 'cross-camera calibration' ${o%.txt}.klt.log | cut -d';' -f1,2 | sed "s/^/$s: /"
      [ -s $o ] && echo "$cfg" > ${o%.txt}.cfg
    fi
    [ -s $o ] || { echo "$s: no tracks"; rc=1; continue; }
    echo "$s: $(grep -a -c '^F ' $o) frames"
  elif flight $s; then
    # a flight recording: the stereo pair as on TUM-VI, every image a frame, the first frame T0 s after the first
    # image (the recordings start in the air: attitude from the accelerometer of the second before, no gyroscope
    # bias from it); XLIVE=1: the cross-camera gate follows a fit of the matches seen so far
    mkdir -p $TRK_FLY; o=$TRK_FLY/${s}${TRKV:-}_st.txt
    fe=$(flight_env $s); fv() { echo "$fe" | sed -n "s/^$1=//p" | tail -1; }
    t0=${T0:-$(fv T0)}; maxr=${MAXR:-$(fv MAXR)}
    # (MASK=1, here or in flight.env: the vehicle's own parts in the images, as srif-track mask finds them from the
    # whole recording: no corner there, and run.sh makes no photometric point there)
    mk=$TRK_FLY/${s}_mask; mopt=
    if [ "${MASK:-$(fv MASK)}" = 1 ]; then
      for c in 0 1; do
        [ -s $mk$c.png ] || $G $T mask $FLYD/$s/mav0 $mk$c.png --cam cam$c --threads ${THREADS:-4} 2>&1 | tail -1 | sed "s/^/$s: mask, /"
      done
      mopt=$([ -s ${mk}0.png ] && [ -s ${mk}1.png ] && echo --mask ${mk}0.png,${mk}1.png)
    fi
    [ -s $o ] || $G $T klt $FLYD/$s/mav0 $o --tumvi --stereo --t0 ${t0:-1.2} ${DUR:+--dur $DUR} --zero-bg --maxr ${maxr:-330} --mindist ${MINDIST:-22} $mopt \
      --angular 2.5 --anchor 3 --step ${STEP:-1} ${NFEAT:+--nfeat $NFEAT} $([ "${XLIVE:-0}" = 1 ] && echo --xcal-live) $([ -n "${XCAL:-}" ] && echo --xcal $XCAL) --threads ${THREADS:-4} --log ${o%.txt}.klt.log 2>&1 | tail -1 | sed "s/^/$s: /" | cut -c1-200
    [ -s $o ] || { echo "$s: no tracks"; rc=1; continue; }
    echo "$s: $(grep -a -c '^F ' $o) frames"
  else
    echo "$s: no such recording in $SRIF_DATA (get_lamaria.sh $s, get_tumvi.sh $s, get_euroc.sh $s, get_uzhfpv.sh $s or get_masala.sh)"
  fi
done
echo TRACKS_END
exit $rc
