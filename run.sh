#!/bin/bash
# run.sh <tag> <seq> [ENV=val ...] : the estimator on one recording, then its evaluation.
#   tracks      the tracks file of tracks.sh (srif-track): LaMAria <work>/tracks/lamaria/<seq>rsY2.txt, TUM-VI
#               <work>/tracks/tumvi/<seq>anc_st.txt (TRKV=<variant> / TRK=<dir> select others, TRACKS=<file> any file;
#               locations: tools/paths.sh)
#   estimator   srif (core/): square-root filter + photometric front end, reference configuration below
#   evaluation  srif-eval: ATE (.sum), error per 5 s window (.rpe; LaMAria; against pgt_imu.txt with --interp --snap
#               on the recordings that have one)
# Results: <out>/<seq>_<tag>.{txt,log,sum,rpe,obs} (SRIF_OUT, default <work>/out). A LaMAria recording is one with a
# folder <data>/lamaria/<seq>/raw (SRIF_DATA, default ~/data), anything else is taken as a TUM-VI sequence name
# (room1, corridor1, ...) in <data>/tumvi/dataset-<seq>_512_16. LaMAria images: the .vrs recording
# <data>/lamaria/dl/<seq>/<seq>.vrs (automatic when raw/cam0/data holds no PNG file, or VRS=1).
# Settings (data, work and output roots, binaries) and the compatibility rule of this repository: tools/paths.sh.
# Later ENV=val arguments override every setting here (e.g. OMP_NUM_THREADS=4 ITERS=8 PROB=0 MAXF=600 PROF=1 BIN=...).
# Device profile: on a LaMAria recording the settings of profiles/aria.env are added (calibration states with their
# safe start, the parasitic-light row time and the linear cross-blur where the recording has expo.csv, the Earth's
# vertical rate, historical keyrigs, the elevation sky rule off, the label-map rule's parameters, the start's safety
# net VIASN, the tracking-lost rule TRKPTS), through
# run_profile.sh; PROFILE=none gives the settings of this file alone, PROFILE=<name or .env file> another profile
# (PROFILE=aria_rgb: with the RGB camera; PROFILE=aria_v2: the profile before the linear cross-blur and the label-map
# rule; PROFILE=aria_v1: the profile before 2026-11-26). TUM-VI sequences get no profile (PROFILE=tumvi is empty).
# Label maps (profile runs, run_profile.sh): SRIF_SEM=<dir> in the environment adds SEMMASK=<dir>/<seq>.sem when that
# file exists and no SEMMASK is given; SRIF_SEMDELAY=<n> adds SEMDELAY=<n> unless SEMDELAY is given.
# Binaries: BIN (estimator, default <bindir>/srif), EVAL (default <bindir>/srif-eval), <bindir> = SRIF_BINDIR
# (default srif/target/vrs/release). Memory: the run goes through tools/memguard.sh, with a virtual-memory cap of
# MEMCAP MB (default 6000).
tag=$1; n=$2; shift 2
S=$(cd "$(dirname "$0")" && pwd); . $S/tools/paths.sh
prof=; for kv in "$@"; do case $kv in PROFILE=*) prof=${kv#PROFILE=};; esac; done
[ -z "$prof" ] && lamaria $n && prof=aria
if [ -n "$prof" ] && [ "$prof" != none ]; then exec $S/run_profile.sh $prof $tag $n "$@" PROFILE=none; fi
mkdir -p $OUT; cd $WROOT
o=$OUT/${n}_$tag
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
# sensors and noise
export KB=1 TILT0=.03 VEL0=.1 BG0=.01 SIGPX=.3 BAW=8.6e-4 BGW=2.2e-5 HUBER=1.5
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
export PHOTO=1 PHFAR=.2 PHMIN=.3 SKYEL=3 PHCORN=.1 PHSML=2 OBSLOG=$o.obs
if lamaria $n; then
  L=$LAMD/$n; kind=lamaria
  export GRAVITY=9.806 PHCAL=$L/raw/aria_cal.txt PHARIA=1 PHDIR=$L/raw PHMAXR=300 PHN=250 PHSTEREO=1 PHXFOLLOW=1 PHCAMS=2
else
  L=$TUMD/dataset-${n}_512_16/mav0; kind=tumvi
  [ -d $L ] || { echo "$n: no recording: neither $LAMD/$n/raw nor $L (get_lamaria.sh $n or get_tumvi.sh $n)"; exit 1; }
  export PHCAL=$(tumcal $n) PHDIR=$L PHN=350
fi
for kv in "$@"; do export "$kv"; done
# LaMAria images from the .vrs recording (PHVRS; the binary is built with the feature vrs, README.md "Build")
# when VRS=1, or when <data>/lamaria/dl/<seq>/<seq>.vrs exists and raw/cam0/data holds no image; VRS=0: never
if [ $kind = lamaria ] && [ -z "$PHVRS" ] && [ "${VRS:-}" != 0 ]; then
  V=$LAMD/dl/$n/$n.vrs
  if [ -s $V ] && { [ "${VRS:-}" = 1 ] || [ -z "$(find $L/raw/cam0/data -maxdepth 1 -name '*.png' -print -quit 2>/dev/null)" ]; }; then export PHVRS=$V; fi
fi
if [ $kind = lamaria ]; then trk=$TRK_LAM/${n}${TRKV:-rsY}2.txt; else trk=${TRK:-$TRK_TUM}/${n}anc_st.txt; fi
[ -n "$TRACKS" ] && trk=$TRACKS   # (TRACKS=<file>: this tracks file)
[ -s $trk ] || { echo "$n: no tracks file $trk (srif/tracks.sh $n)"; exit 1; }
EVAL=${EVAL:-$SRIF_BINDIR/srif-eval}
( ulimit -v $(( ${MEMCAP:-6000} * 1024 )); exec $G ${BIN:-$SRIF_BINDIR/srif} real $trk - $o.txt 2>$o.log )
if [ $kind = lamaria ]; then
  $EVAL ate $L/raw $o.txt 2>&1 | tail -1 | cut -c1-200 > $o.sum
  GT=$L/pgt.txt; I=
  if [ -s $L/pgt_imu.txt ]; then GT=$L/pgt_imu.txt; I="--interp --snap"; fi
  $EVAL rpe $GT 5 5 $o.txt --summary $I 2>/dev/null | sed 's/^[^:]*: //' > $o.rpe
  echo "$n $tag: $(cut -c1-62 $o.rpe) | $(grep -o 'ATE se3 [0-9.]* m' $o.sum) | $(grep -a -o '[0-9.]* ms/frame, [0-9.]* iterations/frame' $o.log | tail -1)"
else
  $EVAL ate $L $o.txt 2>&1 | tail -1 | cut -c1-200 > $o.sum
  echo "$n $tag: $(cut -c20-150 $o.sum) | $(grep -a -o '[0-9.]* ms/frame, [0-9.]* iterations/frame' $o.log | tail -1)"
fi
