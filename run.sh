#!/bin/bash
# run.sh <tag> <seq> [ENV=val ...] : the estimator on one recording, then its evaluation.
#   tracks      the tracks file of tracks.sh (srif-track): LaMAria <work>/tracks/lamaria/<seq>rsY2.txt, TUM-VI
#               <work>/tracks/tumvi/<seq>anc_st.txt, UZH-FPV <work>/tracks/uzhfpv/<seq>_st.txt (CAUSAL=0: those of
#               tracks.sh CAUSAL=0, <seq>_batch_st.txt). TRKV=<variant> / TRK=<dir> select others, TRACKS=<file> any
#               file; locations: tools/paths.sh
#   estimator   srif (core/): square-root filter + photometric front end, reference configuration below
#   evaluation  srif-eval: ATE (.sum), error per 5 s window (.rpe; LaMAria; against pgt_imu.txt with --interp --snap
#               on the recordings that have one), the leader board's relative error (.fpv; UZH-FPV sequences with
#               public ground truth), computed on the trajectory in the leader board's format (.lb.txt)
# Results: <out>/<seq>_<tag>.{txt,log,sum,rpe,fpv,lb.txt,obs} (SRIF_OUT, default <work>/out). A LaMAria recording is one with
# a folder <data>/lamaria/<seq>/raw (SRIF_DATA, default ~/data); one with a folder <data>/euroc/<seq>/mav0 is a
# recording in EuRoC layout with pinhole cameras (radial-tangential distortion; its camera models
# <work>/tracks/euroc/<seq>_cal.txt are written by tracks.sh); a UZH-FPV sequence is one with a folder
# <data>/uzhfpv/<seq>/mav0 (get_uzhfpv.sh), a flight recording one with <data>/flight/<seq>/mav0 (get_masala.sh);
# anything else is taken as a TUM-VI sequence name
# (room1, corridor1, ...) in <data>/tumvi/dataset-<seq>_512_16. LaMAria images: the .vrs recording
# <data>/lamaria/dl/<seq>/<seq>.vrs (automatic when raw/cam0/data holds no PNG file, or VRS=1).
# Settings (data, work and output roots, binaries) and the compatibility rule of this repository: tools/paths.sh.
# VIZ=1 also writes the record for the viewer, <out>/<seq>_<tag>.viz (view.sh <tag> <seq> shows it; viz/README.md).
# Later ENV=val arguments override every setting here (e.g. OMP_NUM_THREADS=4 ITERS=8 PROB=0 MAXF=600 PROF=1 BIN=...).
# Device profile: on a LaMAria recording the settings of profiles/aria.env are added through run_profile.sh (baseline
# 6.2: calibration states with their safe start, the parasitic-light row time and the linear cross-blur where the
# recording has expo.csv, the Earth's vertical rate, historical keyrigs, the label-map rule, the start's safety net,
# the tracking-lost and bias-jump rules, the RGB camera where the recording has its .vrs, the fix of a start at rest, and
# the SIFT tracker inside the filter with its place rigs). PROFILE=none gives the settings of this file alone,
# PROFILE=<name or .env file> another profile (PROFILE=aria_v3: the default of baseline n.5; aria_v2, aria_v1: earlier
# ones; aria_rgb: aria_v2 with the RGB camera). TUM-VI sequences get no profile (PROFILE=tumvi is empty).
# On a UZH-FPV sequence the settings of profiles/uzhfpv.env are added the same way.
# Label maps (profile runs, run_profile.sh): SRIF_SEM=<dir> in the environment adds SEMMASK=<dir>/<seq>.sem when that
# file exists and no SEMMASK is given; SRIF_SEMDELAY=<n> gives SEMDELAY=<n> in place of the profile's 3.
# Binaries: BIN (estimator, default <bindir>/srif), EVAL (default <bindir>/srif-eval), <bindir> = SRIF_BINDIR
# (default srif/target/vrs/release). Memory: the run goes through tools/memguard.sh, with a virtual-memory cap of
# MEMCAP MB (default 6000; 12000 with the SIFT tracker inside, LIVESIFT=1: a cap, not what a run needs, about 2 GB).
# Threads: OMP_NUM_THREADS (default 4) of the estimator, LIVESIFTTHREADS (default 3) of the SIFT tracker beside it; no
# result depends on either.
tag=$1; n=$2; shift 2
S=$(cd "$(dirname "$0")" && pwd); . $S/tools/paths.sh
prof=; for kv in "$@"; do case $kv in PROFILE=*) prof=${kv#PROFILE=};; esac; done
[ -z "$prof" ] && lamaria $n && prof=aria
[ -z "$prof" ] && uzhfpv $n && prof=uzhfpv
if [ -n "$prof" ] && [ "$prof" != none ]; then exec $S/run_profile.sh $prof $tag $n "$@" PROFILE=none; fi
mkdir -p $OUT; cd $WROOT
o=$OUT/${n}_$tag
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} LIVESIFTTHREADS=${LIVESIFTTHREADS:-3}
# sensors and noise
export KB=1 TILT0=.03 VEL0=.1 BG0=.01 SIGPX=.3 BAW=8.6e-4 BGW=2.2e-5 BAWZ=-1 HUBER=1.5
# estimator: 1 keyframe + 30 latents, host-relative points linearized early with first-estimate Jacobians, camera
# rotations and positions estimated, probation of new points, one Gauss-Newton iteration per solve
export CAL=r0t0r1t1 POL=0 GATEMODE=1 GATE=3.5 GAPMAX=300 HOST=1 EARLY=1 NKIMU=1 FEJ=1 MATSIG=.2 NKF=1 LAT=30 SEL=0 PROB=3 ITERS=1
# bounded work per frame: a non-keyframe leaves the block one frame after it leaves the newest frames, at most two
# frames are eliminated per slide, the start-up window shrinks by one frame per slide (33 ms per frame on 4 threads)
export NKHOLD=1 ELIMMAX=2 INITSTEP=1
# start: the first 11 frames are aligned before the first solve (velocity and tilt from the corner tracks and the
# inertial samples); a refused alignment starts again from a first frame 1 s later, up to 5 s; no pose is written
# before the filter starts (docs/DESIGN.md section 7). VIA=0 switches it off (the reference configuration of
# regress.sh). VIARULE=2: the filter is started at rest only when there is little parallax AND the fit is slow or the
# accelerometer is quiet; otherwise it waits within the grace time and then takes the candidate velocity with a prior
# as wide as its scale uncertainty; a speed bound (VIAVMAX 3 m/s), only plausible candidates taken or carried, and at
# the end of the grace time the plausible candidates refused earlier from the same first frame. VIARULE=1: without
# the speed bound and the pool; VIARULE=0: the first rule.
export VIA=10 VIAT=5 VIAFIT=5 VIARULE=2
# front end
export PHOTO=1 PHFAR=.2 PHMIN=.3 SKYEL=3 PHCORN=.1 PHSML=2 PHMASK= OBSLOG=$o.obs
if lamaria $n; then
  L=$LAMD/$n; kind=lamaria
  export GRAVITY=9.806 PHCAL=$L/raw/aria_cal.txt PHARIA=1 PHDIR=$L/raw PHMAXR=300 PHN=250 PHSTEREO=1 PHXFOLLOW=1 PHCAMS=2
elif euroc $n; then
  L=$EURD/$n/mav0; kind=euroc
  # (PHMAXR: the front end's image circle; a pinhole image has none, so the half diagonal of the image)
  export PHCAL=$TRK_EUR/${n}_cal.txt PHRADTAN=1 PHDIR=$L PHN=350
  # (a drive of a car, written by get_kitti.sh: it begins with the car under way, so the start's bound on the speed
  # is that of a car, not of a walker, and the tracks of 10 Hz images at that speed fit less tightly)
  case $n in kitti_*) export VIAVMAX=60 VIAFIT=10;; esac
  export PHMAXR=$(awk '{ sub(/#.*/, "") } /^resolution:/ { gsub(/[][,]/, " "); print int(sqrt($2 * $2 + $3 * $3) / 2) + 1; f = 1 } END { if (!f) print 2000 }' $L/cam0/sensor.yaml)
elif uzhfpv $n; then
  # (640 x 480 fisheye pair, the whole image is inside the lens circle: PHMAXR bounds the field of view used)
  L=$UZHD/$n/mav0; kind=uzhfpv
  export PHCAL=$UZHD/$n/kb.txt PHDIR=$L PHN=350 PHMAXR=330
elif flight $n; then
  # (a flight recording: tools/paths.sh; the settings of <seq>/flight.env after the ones above)
  L=$FLYD/$n/mav0; kind=flight
  export PHCAL=$FLYD/$n/kb.txt PHDIR=$L PHN=350
  while IFS= read -r kv; do case $kv in T0=*) ;; MAXR=*) export PHMAXR=${kv#MAXR=};; MASK=*) fmask=${kv#MASK=};; *) export "$kv";; esac; done <<< "$(flight_env $n)"
  # (MASK=1 in flight.env: the masks of the vehicle's own parts that tracks.sh made; PHMASK=<files> among the arguments: those)
  mk=$TRK_FLY/${n}_mask; if [ "${fmask:-}" = 1 ] && [ -s ${mk}0.png ] && [ -s ${mk}1.png ]; then export PHMASK=${mk}0.png,${mk}1.png; fi
else
  L=$TUMD/dataset-${n}_512_16/mav0; kind=tumvi
  [ -d $L ] || { echo "$n: no recording: neither $LAMD/$n/raw, $EURD/$n/mav0, $UZHD/$n/mav0, $FLYD/$n/mav0 nor $L (get_lamaria.sh, get_euroc.sh, get_uzhfpv.sh, get_masala.sh or get_tumvi.sh)"; exit 1; }
  export PHCAL=$(tumcal $n) PHDIR=$L PHN=350
fi
for kv in "$@"; do export "$kv"; done
# VIZ=1: the record for the viewer, <out>/<seq>_<tag>.viz (viz/README.md; look at it with view.sh <tag> <seq>)
if [ "${VIZ:-}" = 1 ]; then export VIZREC=${VIZREC:-$o.viz} VIZNAME=${VIZNAME:-$n}; fi
if [ $kind = uzhfpv ]; then
  # (the tracks and the masks of tracks.sh: as they are known while the recording runs; CAUSAL=0: those made from
  # the whole recording)
  if [ "${CAUSAL:-1}" != 0 ]; then export MASK=${MASK:-live}; else export TRKV=${TRKV:-_batch}; fi
  # the drone's own frame in the images, no photometric point there: MASK=live, the lists of masks of tracks.sh;
  # otherwise its two masks of the whole recording; MASK=0: none; PHMASK=<files> among the arguments: those
  mk=$TRK_UZH/${n}_mask; given=0; for kv in "$@"; do case $kv in PHMASK=*) given=1;; esac; done
  if [ $given = 1 ] || [ "${MASK:-1}" = 0 ]; then :
  elif [ "${MASK:-1}" = live ]; then
    [ -s ${mk}live0.txt ] && [ -s ${mk}live1.txt ] || { echo "$n: no lists of masks ${mk}live{0,1}.txt (srif/tracks.sh $n)"; exit 1; }
    export PHMASK=${mk}live0.txt,${mk}live1.txt
  elif [ -s ${mk}0.png ] && [ -s ${mk}1.png ]; then export PHMASK=${mk}0.png,${mk}1.png; fi
fi
# LaMAria images from the .vrs recording (PHVRS; the binary is built with the feature vrs, README.md "Build")
# when VRS=1, or when <data>/lamaria/dl/<seq>/<seq>.vrs exists and raw/cam0/data holds no image; VRS=0: never
if [ $kind = lamaria ] && [ -z "$PHVRS" ] && [ "${VRS:-}" != 0 ]; then
  V=$LAMD/dl/$n/$n.vrs
  if [ -s $V ] && { [ "${VRS:-}" = 1 ] || [ -z "$(find $L/raw/cam0/data -maxdepth 1 -name '*.png' -print -quit 2>/dev/null)" ]; }; then export PHVRS=$V; fi
fi
if [ $kind = lamaria ]; then trk=$TRK_LAM/${n}${TRKV:-rsY}2.txt
elif [ $kind = euroc ]; then trk=${TRK:-$TRK_EUR}/${n}_st.txt
elif [ $kind = uzhfpv ]; then trk=${TRK:-$TRK_UZH}/${n}${TRKV:-}_st.txt
elif [ $kind = flight ]; then trk=${TRK:-$TRK_FLY}/${n}${TRKV:-}_st.txt
else trk=${TRK:-$TRK_TUM}/${n}anc_st.txt; fi
[ -n "$TRACKS" ] && trk=$TRACKS   # (TRACKS=<file>: this tracks file)
[ -s $trk ] || { echo "$n: no tracks file $trk (srif/tracks.sh $n)"; exit 1; }
EVAL=${EVAL:-$SRIF_BINDIR/srif-eval}
[ "${LIVESIFT:-0}" = 0 ] && cap=6000 || cap=12000
( ulimit -v $(( ${MEMCAP:-$cap} * 1024 )); exec $G ${BIN:-$SRIF_BINDIR/srif} real $trk - $o.txt 2>$o.log )
if [ $kind = lamaria ]; then
  $EVAL ate $L/raw $o.txt 2>&1 | tail -1 | cut -c1-200 > $o.sum
  GT=$L/pgt.txt; I=
  if [ -s $L/pgt_imu.txt ]; then GT=$L/pgt_imu.txt; I="--interp --snap"; fi
  $EVAL rpe $GT 5 5 $o.txt --summary $I 2>/dev/null | sed 's/^[^:]*: //' > $o.rpe
  echo "$n $tag: $(cut -c1-62 $o.rpe) | $(grep -o 'ATE se3 [0-9.]* m' $o.sum) | $(grep -a -o '[0-9.]* ms/frame, [0-9.]* iterations/frame' $o.log | tail -1)"
elif [ $kind = uzhfpv ]; then
  ms=$(grep -a -o '[0-9.]* ms/frame, [0-9.]* iterations/frame' $o.log | tail -1)
  # the trajectory as the leader board takes it, on the camera's clock like the ground truth: each pose with the stamp
  # of its image as distributed (tools/uzhfpv_submit.awk); the relative error is computed on this file
  awk -f $S/tools/uzhfpv_submit.awk $UZHD/$n/times.txt $o.txt > $o.lb.txt
  if [ -s $UZHD/$n/groundtruth.txt ]; then
    $EVAL ate $L $o.txt 2>&1 | tail -1 | cut -c1-200 > $o.sum
    $EVAL fpv --xyzw $UZHD/$n/groundtruth.txt $o.lb.txt 2>&1 | tail -1 > $o.fpv
    echo "$n $tag: $(grep -o 'rel. translation.*samples)' $o.fpv) | $(grep -o 'ATE se3 [0-9.]* m' $o.sum) | $ms"
  else
    echo "$n $tag: no public ground truth; $(wc -l < $o.txt) poses | $ms"
  fi
elif [ $kind = flight ]; then
  # (the ground truth of a flight recording can be at a few Hz: poses up to 1 s apart are not a gap)
  $EVAL ate $L $o.txt --gap 1 2>&1 | tail -1 | cut -c1-200 > $o.sum
  echo "$n $tag: $(cut -c20-150 $o.sum) | $(grep -a -o '[0-9.]* ms/frame, [0-9.]* iterations/frame' $o.log | tail -1)"
else
  $EVAL ate $L $o.txt 2>&1 | tail -1 | cut -c1-200 > $o.sum
  echo "$n $tag: $(cut -c20-150 $o.sum) | $(grep -a -o '[0-9.]* ms/frame, [0-9.]* iterations/frame' $o.log | tail -1)"
fi
