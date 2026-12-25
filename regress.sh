#!/bin/bash
# regress.sh [quick|full] : regression suite of the srif workspace. Run it after every change; it ends with
# "REGRESS PASS" (exit 0) or "REGRESS FAIL: <tests>" (exit 1).
#
#   quick (5 minutes on 4 threads of a loaded machine, builds incremental): unit tests of every crate (estimator
#         in double and in single precision, models, eval, track, sift, viz; the GPU crate where a GPU is present), selftest
#         (both precisions), 300-frame runs of
#         LaMAria R_01_easy (complete pipeline: front end + estimator) compared with stored references, among them
#         the default itself (run.sh with the Aria profile aria, named explicitly, without label maps: `default_aria`;
#         TUM-VI room1 with run.sh: `default_room1`) and two earlier defaults (`default`: the profile aria_v2, the
#         one that reference was recorded with; `default_v3`: aria_v3, baseline n.5), the
#         simulation, thread-count independence, the GPU paths against the CPU (where a GPU is present).
#   full: quick + more configurations (TUM-VI room1 in the reference configuration, a second set of calibration
#         blocks, single precision on the GPU, all GPU stages in the loop, the tracker on the GPU against the CPU).
#
# Recordings it needs (data root SRIF_DATA: tools/paths.sh): LaMAria R_01_easy (get_lamaria.sh R_01_easy) and TUM-VI
# room1 (get_tumvi.sh room1). Their tracks are stored here (regress/tracks/, the first 300 frames of the files the
# references were recorded with). Without a recording the runs on it are skipped with a message and the suite ends
# with "REGRESS INCOMPLETE" (exit 3), never with PASS. Needs xz and sha256sum.
#
# Environment: THREADS (default 4) threads per run and compiler jobs; NOBUILD=1 uses the binaries as they are;
# NOUNIT=1 skips the unit tests; NOGPU=1 skips the GPU tests; CUDA_HOME (default /usr/local/cuda-13.5, else /usr/local/cuda); ROUNDING=1 (see
# tolerances); KEEP=1 keeps the run outputs (target/regress_out); B64=<binary>, B32=<binary>: run these estimator
# binaries (double, single precision) instead of the ones built here (with NOBUILD=1).
#
# Tolerances. Every comparison with a stored reference is EXACT by default: the code is deterministic on one machine
# with one toolchain (fixed chunking, fixed summation order, independent of the number of threads). A different
# compiler, CPU or library version changes the rounding; then run with ROUNDING=1, which accepts the following
# differences of the positions (largest over the stored lines) and ignores the log lines:
#   runs with the front end in the loop: 2e-2 m (alignments amplify rounding: mm after a few hundred frames);
#   runs on a fixed observation log and the simulation: 1e-6 m / relative 1e-6 on the printed numbers.
# Live comparisons (no stored reference):
#   1 thread against THREADS threads: exact (trajectory and observation log), any machine;
#   GPU front end with PHPRE=0 (GPUSTAGES=photo; the predictions on the host) against the CPU: exact (the kernels
#   reproduce the CPU's bits);
#   GPU front end with PHPRE=1 (the default in single precision: predictions, warps, epipolar traces and the geometry
#   of new points on the device, another rounding of the camera models), front end in the loop: positions within
#   2e-2 m;
#   GPU solve + elimination on a fixed observation log against the CPU, the rows of the points on the device
#   (GPURES=1, the default) and on the host (GPURES=0): positions within 1e-6 m (other summation orders, the latents
#   and the rows given up to the dense block through Gram matrices in double: 2e-9 m after 300 frames);
#   (full) the same in single precision (the GPU's normal equations accumulated in double, GPUMIX=1, the default):
#   positions within 1e-3 m (4e-4 m measured; the CPU in single precision differs from itself by as much under a
#   change of summation order);
#   all GPU stages with the front end in the loop: positions within 2e-2 m;
#   single precision against double: positions within 0.5 m after 300 frames and within 0.05 m after 100 (it is a
#   check that single precision works at all; its accuracy is in core/README.md).
#
# References: regress/*.ref, one per configuration: the last 50 lines of the trajectory without the run-time column
# and the final lines of the log without times. Regenerate them (after a change that is meant to change results, or on
# a new machine) with
#     REGEN=1 srif/regress.sh full
# (REGEN=<name>,<name>: only those references) then look at `diff` of regress/ before committing: every changed file is
# a changed result.
set -u
MODE=${1:-quick}
case $MODE in quick|full) ;; *) echo "usage: regress.sh [quick|full]"; exit 2;; esac
cd "$(dirname "$0")"; S=$PWD
. $S/tools/paths.sh
TH=${THREADS:-4}; REF=$S/regress; O=$S/target/regress_out
# (the references hold no label maps: run_profile.sh must not add them from the caller's environment, and the
# estimator must not read them from it)
unset SRIF_SEM SRIF_SEMDELAY SRIF_SEMLIVE SEMMASK SEMDELAY SEMLIVE
mkdir -p $O $REF $WROOT; rm -f $O/*
FAILS=""; NPASS=0; MISSING=""
pass() { echo "  PASS  $1${2:+  ($2)}"; NPASS=$((NPASS + 1)); }
fail() { echo "  FAIL  $1${2:+  ($2)}"; FAILS="$FAILS $1"; }
skip() { echo "  SKIP  $1${2:+  ($2)}"; }
sec() { echo "== $* ($(date +%T))"; }
# REGEN=1: every reference; REGEN=a,b: those named
regen() { case ${REGEN:-0} in 0) return 1;; 1) return 0;; *) case ",$REGEN," in *,$1,*) return 0;; esac; return 1;; esac; }

# ---- GPU present?
GPU=0
if [ "${NOGPU:-0}" != 1 ] && nvidia-smi -L > /dev/null 2>&1; then
  : ${CUDA_HOME:=/usr/local/cuda-13.5}; [ -d $CUDA_HOME ] || CUDA_HOME=/usr/local/cuda
  [ -x $CUDA_HOME/bin/nvcc ] && GPU=1
fi
export CUDA_HOME=${CUDA_HOME:-/usr/local/cuda}
[ $GPU = 1 ] || echo "(no GPU or no CUDA toolkit: the GPU tests are skipped)"

# ---- builds: double (default), single (--features f32), and with the GPU paths
# the estimator: its package and binary
PKG=srif; EXE=srif
B64=${B64:-$S/target/regress/release/$EXE}; B32=${B32:-$S/target/regress32/release/$EXE}
BCU=$S/target/regresscu/release/$EXE; BCU32=$S/target/regresscu32/release/$EXE
bld() { local t=$1; shift; TARGET=$t JOBS=$TH ./build.sh build --release "$@" > $O/build_$t.txt 2>&1 || { tail -30 $O/build_$t.txt; fail "build-$t"; return 1; }; }
if [ "${NOBUILD:-0}" != 1 ]; then
  sec "build"
  bld regress -p $PKG --features vrs && pass "build double"
  bld regress32 -p $PKG --features f32,vrs && pass "build single"
  if [ $GPU = 1 ]; then
    bld regresscu -p $PKG --features cuda,vrs && pass "build double + cuda"
    if [ $MODE = full ]; then bld regresscu32 -p $PKG --features cuda,f32,vrs && pass "build single + cuda"; fi
  fi
fi

# ---- unit tests
if [ "${NOUNIT:-0}" != 1 ]; then
sec "unit tests"
ut() { local name=$1 t=$2; shift 2
  if TARGET=$t JOBS=$TH ./build.sh test --release "$@" > $O/test_$name.txt 2>&1; then
    pass "unit tests $name" "$(grep -a '^test result' $O/test_$name.txt | awk '{p+=$4; f+=$6} END{print p " passed, " f " failed"}')"
  else fail "unit-tests-$name"; grep -a "FAILED\|panicked\|error" $O/test_$name.txt | head -10; fi; }
ut estimator regress -p $PKG --features vrs
ut estimator-f32 regress32 -p $PKG --features f32,vrs
ut models regress -p srif-models
ut eval regress -p srif-eval
ut track regress -p srif-track
ut sift regress -p srif-sift
ut viz regress -p srif-viz
if [ $GPU = 1 ]; then ut gpu regresscu -p srif-gpu -- --test-threads=1; else skip "unit tests gpu" "no GPU"; fi
if [ $GPU = 1 ] && [ $MODE = full ]; then ut gpu-f32 regresscu32 -p srif-gpu --features f32 -- --test-threads=1; fi
fi

# ---- selftest
sec "selftest"
for b in "double $B64" "single $B32"; do set -- $b
  if $G $2 selftest > $O/selftest_$1.txt 2>&1 && ! grep -q "FAIL" $O/selftest_$1.txt; then pass "selftest $1" "$(grep -c ' OK ' $O/selftest_$1.txt) checks"
  else fail "selftest-$1"; grep -v " OK " $O/selftest_$1.txt | head -5; fi
done

# ---- runs
L=$LAMD/R_01_easy; LV=$LAMD/dl/R_01_easy/R_01_easy.vrs; MT=$TUMD/dataset-room1_512_16/mav0
# the tracks files the references were recorded with, their first 300 frames (regress/tracks/; the estimator keeps
# only the first MAXF frames of a tracks file, so for runs of at most 300 frames these are the full files). Today's
# tracker makes slightly different tracks (its epipolar test changed after these were made), so tracks.sh output
# would not reproduce the references.
TRK=$O/R_01_easyrsY2_300.txt; TRKT=$O/room1anc_st_300.txt
for f in $TRK $TRKT; do xz -dc $REF/tracks/$(basename $f).xz > $f 2>/dev/null || rm -f $f; done
(cd $O && sha256sum -c --quiet $REF/tracks/SHA256SUMS) || { echo "regress/tracks: the stored tracks files are damaged (xz, sha256)"; exit 1; }
# the recordings on disk? (R_01_easy: prepared folder and .vrs; room1: the mav0 folder)
HAVEL=1; for f in $L/raw/aria_cal.txt $L/raw/cam0/expo.csv $LV; do [ -s $f ] || { HAVEL=0; MISSING="$MISSING $f"; }; done
HAVET=1; for f in $MT/cam0/data.csv; do [ -s $f ] || { HAVET=0; MISSING="$MISSING $f"; }; done
if [ $HAVEL = 0 ] || [ $HAVET = 0 ]; then
  echo "(recordings missing:$MISSING"
  echo " the runs on them are skipped; get them with: srif/get_lamaria.sh R_01_easy; srif/get_tumvi.sh room1)"
fi
noL() { skip "$1" "no LaMAria R_01_easy recording"; INCOMPLETE="${INCOMPLETE:-} $1"; }
noT() { skip "$1" "no TUM-VI room1 recording"; INCOMPLETE="${INCOMPLETE:-} $1"; }
INCOMPLETE=""
# reference configuration (as srif/run.sh on a LaMAria recording, without the start alignment and the profile),
# LaMAria R_01_easy
lam() {
  export KB=1 TILT0=.03 VEL0=.1 BG0=.01 SIGPX=.3 BAW=8.6e-4 BGW=2.2e-5 HUBER=1.5
  export CAL=r0t0r1t1 POL=0 GATEMODE=1 GATE=3.5 GAPMAX=300 HOST=1 EARLY=1 NKIMU=1 FEJ=1 MATSIG=.2 NKF=1 LAT=30 SEL=0 PROB=3 ITERS=1
  export NKHOLD=1 ELIMMAX=2 INITSTEP=1
  export PHOTO=1 PHFAR=.2 PHMIN=.3 SKYEL=3 PHCORN=.1 PHSML=2
  export GRAVITY=9.806 PHCAL=$L/raw/aria_cal.txt PHARIA=1 PHDIR=$L/raw PHMAXR=300 PHN=250 PHSTEREO=1 PHXFOLLOW=1 PHCAMS=2
  export PHVRS=$LV   # the images
}
tum() {
  local T=$TUMD/dataset-${1}_512_16/mav0
  export KB=1 TILT0=.03 VEL0=.1 BG0=.01 SIGPX=.3 BAW=8.6e-4 BGW=2.2e-5 HUBER=1.5
  export CAL=r0t0r1t1 POL=0 GATEMODE=1 GATE=3.5 GAPMAX=300 HOST=1 EARLY=1 NKIMU=1 FEJ=1 MATSIG=.2 NKF=1 LAT=30 SEL=0 PROB=3 ITERS=1
  export NKHOLD=1 ELIMMAX=2 INITSTEP=1
  export PHOTO=1 PHFAR=.2 PHMIN=.3 SKYEL=3 PHCORN=.1 PHSML=2
  export PHCAL=$(tumcal $1) PHDIR=$T PHN=350
}
# run <name> <binary> <frames> <tracks> <observations> [ENV=val ...] : environment from the function named by CONF
run() { local n=$1 b=$2 f=$3 trk=$4 obs=$5; shift 5
  ( $CONF; export OMP_NUM_THREADS=$TH MAXF=$f OBSLOG=$O/$n.obs; for kv in "$@"; do export "$kv"; done
    cd $WROOT; ulimit -v $(( 6000 * 1024 )); exec $G $b real $trk $obs $O/$n.txt 2> $O/$n.log ) || echo "(exit code $? of $n)" >> $O/$n.log; }
# runsh <name> <seq> <frames> [ENV=val ...] : srif/run.sh itself (its settings and the device profile it picks), the
# outputs renamed to <name>.{txt,log,obs}; the evaluation is not run (EVAL=true)
runsh() { local n=$1 q=$2 f=$3; shift 3
  SRIF_OUT=$O $S/run.sh $n $q MAXF=$f OMP_NUM_THREADS=$TH BIN=$B64 EVAL=true "$@" > $O/$n.out 2> $O/$n.prof || echo "(exit code $? of $n)" >> $O/$n.prof
  local e; for e in txt log obs; do [ -e $O/${q}_$n.$e ] && mv $O/${q}_$n.$e $O/$n.$e; done; rm -f $O/${q}_$n.sum $O/${q}_$n.rpe; }
# (left out too: the counts of alignments and of candidates tried, work done ahead that depends on the threads)
digest() {
  echo "# trajectory: last 50 lines, without the run-time column"
  tail -50 $1.txt | awk '{$NF=""; print}'
  echo "# log, without times and without the per-frame lines of the front end (their counters depend on the threads)"
  grep -a -v '^photo: images from \|^photo frame\|time per frame\|^PROF\|^GPU\|memguard\|^  FRAMETIMES\|photo GPU\|^  time per rig (ms)\|^  alignments (CPU\|^  PHXBLUR: cross-blurred alignments that ran' $1.log | sed 's/ms\/frame [0-9.e+-]*/ms\/frame X/g; s/, [0-9.e+-]* ms\/frame/, X ms\/frame/g; s/ [0-9.e+-]* ms;/ X ms;/g; s/ [0-9.e+-]* ms per image/ X ms per image/g; s/(candidates tried [0-9.e+-]*/(candidates tried X/'
}
# largest difference of the positions (columns 2-4) between two digests or trajectories; exit 1 above tol
dpos() { awk -v tol=$3 'FNR==NR{ if($0 ~ /^# log/) s=1; if(!s && $0 !~ /^#/ && NF>3) a[++n]=$2" "$3" "$4; next }
  { if($0 ~ /^# log/) t=1; if(!t && $0 !~ /^#/ && NF>3){ m++; if(m>n) next; split(a[m],q," "); for(i=1;i<=3;i++){d=q[i]-$(i+1); if(d<0)d=-d; if(d>mx)mx=d} } }
  END{ if(n!=m && !pre){ printf "lines %d vs %d", n, m; exit 1 } printf "%.3g m", mx; exit (mx<=tol?0:1) }' pre=${PRE:-0} $1 $2; }
# a digest with the data root of the paths in its log lines replaced (`<data>/lamaria/...`): references are written in
# this form and hold no data root (e.g. the IMURAW line)
normp() { sed -E 's#[^ ]*/(lamaria|tumvi)/#<data>/\1/#g' "$1"; }
# check <name> <tolerance under ROUNDING=1> : the run's digest against regress/<name>.ref
check() { local n=$1 tol=$2
  if [ ! -s $O/$n.txt ]; then fail "$n" "no trajectory: $(tail -2 $O/$n.log | tr '\n' ' ' | cut -c1-200)"; return; fi
  digest $O/$n > $O/$n.dig
  if regen $n; then normp $O/$n.dig > $REF/$n.ref; pass "$n" "reference written"; return; fi
  if [ ! -s $REF/$n.ref ]; then fail "$n" "no reference regress/$n.ref (REGEN=$n)"; return; fi
  if cmp -s <(normp $O/$n.dig) <(normp $REF/$n.ref); then pass "$n" "exact"; return; fi
  local d rc; d=$(dpos $REF/$n.ref $O/$n.dig ${tol}); rc=$?
  if [ "${ROUNDING:-0}" = 1 ] && [ $rc = 0 ]; then pass "$n" "within rounding tolerance $tol m: $d"; else fail "$n" "differs from the reference: positions by $d; diff $REF/$n.ref $O/$n.dig"; fi
}
# same <name> <a> <b> <tol> [prefix] : two runs of this session (trajectories without the run-time column)
same() { local n=$1 a=$2 b=$3 tol=$4
  awk '{$NF=""; print}' $O/$a.txt > $O/$a.st; awk '{$NF=""; print}' $O/$b.txt > $O/$b.st
  if [ -n "${5:-}" ]; then head -$5 $O/$a.st > $O/$a.st2; mv $O/$a.st2 $O/$a.st; head -$5 $O/$b.st > $O/$b.st2; mv $O/$b.st2 $O/$b.st; fi
  if [ ! -s $O/$a.st ] || [ ! -s $O/$b.st ]; then fail "$n" "missing trajectory"; return; fi
  if cmp -s $O/$a.st $O/$b.st; then pass "$n" "exact, $(wc -l < $O/$a.st) frames"; return; fi
  local d; d=$(dpos $O/$a.st $O/$b.st $tol)
  if [ $? = 0 ] && [ "$tol" != 0 ]; then pass "$n" "positions within $d (tolerance $tol m)"; else fail "$n" "positions differ by $d (tolerance $tol m)"; fi
}

sec "runs, double precision (R_01_easy, 300 frames, $TH threads)"
CONF=lam
if [ $HAVEL = 1 ]; then
run ref $B64 300 $TRK -;                                             check ref 2e-2
run nolat7 $B64 300 $TRK - LAT=0 NKF=7;                              check nolat7 2e-2
run fej0 $B64 300 $TRK - FEJ=0;                                      check fej0 2e-2
run lift $B64 300 $TRK - CAL=r0r1 LIFT=2 LROW=1 FEJ=0 RELIN=2;       check lift 2e-2
run lift0 $B64 300 $TRK - CAL=r0r1 LIFT=2 LROW=1 FEJ=0 RELIN=2 LAT=0; check lift0 2e-2
run lift1 $B64 300 $TRK - CAL=r0r1 LIFT=1;                           check lift1 2e-2
run onecam $B64 300 $TRK - ONECAM=1 PHCAMS=1 PHSTEREO=0 PHXFOLLOW=0 CAL=r0; check onecam 2e-2
run cal $B64 300 $TRK - CAL=r0t0r1t1i0i1gmamtdta CALINT=all;          check cal 2e-2
# the same estimator on the observation log of the reference run (front end out of the loop)
run fixed $B64 300 $TRK $O/ref.obs PHOTO=0;                          check fixed 1e-6
if [ $MODE = full ]; then
  run calfg $B64 300 $TRK - CAL=r0t0r1t1i0i1gm CALINT=f;              check calfg 2e-2
fi
else noL "runs-R_01_easy"; fi
if [ $MODE = full ]; then
  if [ $HAVET = 1 ]; then CONF="tum room1"; run room1 $B64 300 $TRKT -; check room1 2e-2; CONF=lam; else noT room1; fi
fi

# the default: run.sh itself, with the start alignment and (on LaMAria) an Aria profile: the current one, aria, named
# explicitly (`default_aria`: with the RGB camera and the SIFT tracker inside the filter; a change of profiles/aria.env
# changes its result: REGEN=default_aria), and the earlier defaults aria_v2 (`default`) and aria_v3 (`default_v3`)
sec "the default (run.sh, 300 frames, $TH threads)"
if [ $HAVEL = 1 ]; then runsh default R_01_easy 300 TRACKS=$TRK PROFILE=aria_v2; check default 2e-2; else noL default; fi
if [ $HAVEL = 1 ]; then runsh default_v3 R_01_easy 300 TRACKS=$TRK PROFILE=aria_v3; check default_v3 2e-2; else noL default_v3; fi
if [ $HAVEL = 1 ]; then runsh default_aria R_01_easy 300 TRACKS=$TRK PROFILE=aria; check default_aria 2e-2; else noL default_aria; fi
if [ $HAVET = 1 ]; then runsh default_room1 room1 300 TRACKS=$TRKT; check default_room1 2e-2; else noT default_room1; fi

sec "thread-count independence"
CONF=lam
if [ $HAVEL = 1 ]; then
run ref_t1 $B64 120 $TRK - OMP_NUM_THREADS=1
run ref_tn $B64 120 $TRK -
same "threads 1 = $TH (trajectory)" ref_t1 ref_tn 0
if [ -s $O/ref_t1.obs ] && cmp -s $O/ref_t1.obs $O/ref_tn.obs; then pass "threads 1 = $TH (observation log)"; else fail "threads-obslog"; fi
else noL "threads"; fi

sec "simulation"
sim() { local n=$1 b=$2; shift 2
  ( export HUBER=0 OMP_NUM_THREADS=$TH SIMPX=.3 IMUSCALE=.3 EARLY=1 NKIMU=1 FEJ=1 MATSIG=.2 HOST=1 NKF=1 POL=0 LAT=30 SEL=0 EXCITE=15
    for kv in "$@"; do export "$kv"; done; cd $WROOT; $G $b sim $SEED ${T:-100} 120 30 near ) 2>&1 | grep -a "^sim\|^simcal\|panicked\|diverged" | sed 's/[0-9.e+-]* ms\/frame/X ms\/frame/' > $O/$n.txt
  if [ ! -s $O/$n.txt ]; then fail "$n" "no result line"; return; fi
  if regen $n; then cp $O/$n.txt $REF/$n.ref; pass "$n" "reference written"; return; fi
  if cmp -s $O/$n.txt $REF/$n.ref; then pass "$n" "exact"; return; fi
  # (ROUNDING=1: every number within 1e-6 relative)
  if [ "${ROUNDING:-0}" = 1 ] && awk 'FNR==NR{for(i=1;i<=NF;i++)a[FNR,i]=$i; next} {for(i=1;i<=NF;i++){x=a[FNR,i]; y=$i; if((x+0)==x && (y+0)==y){d=x-y; if(d<0)d=-d; s=(x<0?-x:x); if(d>1e-6*s+1e-12) bad=1} else if(x!=y) bad=1}} END{exit bad}' $REF/$n.ref $O/$n.txt; then
    pass "$n" "within relative 1e-6"; else fail "$n" "diff $REF/$n.ref $O/$n.txt"; fi
}
for SEED in 1 2; do
  sim sim$SEED $B64
  sim simlift$SEED $B64 EXCITE=3 LIFT=2 LROW=1 FEJ=0 RELIN=2
done
SEED=1; sim simcal1 $B64 KB=1 SIMSTEREO=.12 SIMROT=10 PROB=3 ITERS=1 NKHOLD=1 ELIMMAX=2 INITSTEP=1 CAL=r0t0r1t1i0i1 CALINT=f SIMK0=0.6,0.5,-0.4 SIMK1=-0.4,0.3,0.6

sec "single precision"
CONF=lam
if [ $HAVEL = 1 ]; then
run ref_f32 $B32 300 $TRK -;                                          check ref_f32 2e-2
run lift_f32 $B32 300 $TRK - CAL=r0r1 LIFT=2 LROW=1 FEJ=0 RELIN=2;    check lift_f32 2e-2
same "single against double, 100 frames" ref_f32 ref 0.05 100
same "single against double, 300 frames" ref_f32 ref 0.5
else noL "single-precision-runs"; fi
SEED=1; sim sim1_f32 $B32; sim simlift1_f32 $B32 EXCITE=3 LIFT=2 LROW=1 FEJ=0 RELIN=2

if [ $GPU = 1 ] && [ $HAVEL = 0 ]; then noL "GPU-against-CPU"
elif [ $GPU = 1 ]; then
  sec "GPU against CPU"
  CONF=lam
  run gpu_photo $BCU 300 $TRK - GPU=1 GPUSTAGES=photo PHPRE=0
  same "GPU front end (PHPRE=0) = CPU (trajectory)" gpu_photo ref 0
  if cmp -s $O/gpu_photo.obs $O/ref.obs; then pass "GPU front end (PHPRE=0) = CPU (observation log)"; else fail "gpu-photo-obslog"; fi
  run gpu_pre $BCU 300 $TRK - GPU=1 GPUSTAGES=photo PHPRE=1
  same "GPU front end (predictions on the device), front end in the loop" gpu_pre ref 2e-2
  run gpu_fixed $BCU 300 $TRK $O/ref.obs PHOTO=0 GPU=1 GPUSTAGES=solve,slide
  same "GPU solve + elimination, rows on the device, fixed observations" gpu_fixed fixed 1e-6
  run gpu_fixed_h $BCU 300 $TRK $O/ref.obs PHOTO=0 GPU=1 GPUSTAGES=solve,slide GPURES=0
  same "GPU solve + elimination, rows on the host, fixed observations" gpu_fixed_h fixed 1e-6
  if [ $MODE = full ]; then
    run gpu_all $BCU 300 $TRK - GPU=1
    same "GPU all stages, front end in the loop" gpu_all ref 2e-2
    run gpu_f32 $BCU32 300 $TRK - GPU=1
    same "GPU all stages, single precision, against CPU single" gpu_f32 ref_f32 0.5
    run fixed_f32 $B32 300 $TRK $O/ref.obs PHOTO=0
    run gpu_fixed_f32 $BCU32 300 $TRK $O/ref.obs PHOTO=0 GPU=1
    same "GPU single precision (rows on the device, mixed precision), fixed observations, against CPU single" gpu_fixed_f32 fixed_f32 1e-3
    # tracker: GPU against CPU on 8 s of TUM-VI room1 (tracks files byte for byte)
    TB=$S/target/regresstrk/release/srif-track; TC=$S/target/regress/release/srif-track
    if [ ! -s $MT/cam0/data.csv ]; then noT "tracker-gpu"
    elif TARGET=regresstrk JOBS=$TH ./build.sh build --release -p srif-track --features cuda > $O/build_trk.txt 2>&1 && \
       TARGET=regress JOBS=$TH ./build.sh build --release -p srif-track > $O/build_trkc.txt 2>&1; then
      M0=$MT
      TA="--tumvi --stereo --t0 -4 --zero-bg --maxr 230 --mindist 22 --angular 2.5 --anchor 3 --dur 8 --threads $TH"
      $G $TC klt $M0 $O/trk_cpu.txt $TA > $O/trk_cpu.log 2>&1; $G $TB klt $M0 $O/trk_gpu.txt $TA --gpu > $O/trk_gpu.log 2>&1
      if [ -s $O/trk_cpu.txt ] && cmp -s $O/trk_cpu.txt $O/trk_gpu.txt; then pass "tracker GPU = CPU" "room1 8 s, $(grep -c '^F ' $O/trk_cpu.txt) frames"
      else fail "tracker-gpu"; fi
    else fail "build-tracker"; fi
  fi
else
  skip "GPU tests" "no GPU"
fi

echo
if [ -n "$FAILS" ]; then echo "REGRESS FAIL:$FAILS  ($NPASS passed; outputs in $O)"; exit 1
elif [ -n "$INCOMPLETE" ]; then
  echo "REGRESS INCOMPLETE: $NPASS checks passed, skipped for lack of recordings:$INCOMPLETE"
  echo "  (needed:$MISSING)"; exit 3
else echo "REGRESS PASS ($NPASS checks, mode $MODE)"; [ "${KEEP:-0}" = 1 ] || rm -f $O/*.obs; exit 0; fi
