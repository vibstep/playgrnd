#!/bin/bash
# run_profile.sh <profile> <tag> <seq> [ENV=val ...] : srif/run.sh with the default of a device family.
# A profile holds what is ADDED to run.sh's own defaults (which hold the start alignment).
#   <profile>  aria | aria_v3 | aria_v2 | aria_v1 | aria_rgb | tumvi (srif/profiles/<profile>.env) or a path to a .env file:
#              plain KEY=value lines, given to run.sh as ENV=val after its own settings; keys starting with RP_ are
#              resolved here per recording:
#                RP_LAMARIA_ONLY=<p1,p2,..> keys starting with one of these prefixes are dropped unless the recording
#                                      is a LaMAria one (a folder <data>/lamaria/<seq>/raw); e.g. CAL: no
#                                      calibration states on TUM-VI (run.sh's CAL=r0t0r1t1 stays)
#                RP_CALMEANDIR=<dir>   (optional) CALMEAN=<dir>/<seq>.txt when that thermal table exists (<dir>
#                                      relative to the work root, or absolute); otherwise the keys starting with
#                                      CALMEAN are dropped (the states start from the factory values; the rest of the
#                                      calibration start stays)
#                RP_NEEDS_EXPO=<p1,p2,..> keys starting with one of these prefixes are dropped unless
#                                      <PHDIR>/cam0/expo.csv and cam1/expo.csv exist (PHDIR: the one of the command
#                                      line, else run.sh's <data>/lamaria/<seq>/raw)
#                RP_NEEDS_VRS=<p1,p2,..> keys starting with one of these prefixes are dropped when the recording has no
#                                      .vrs file (<data>/lamaria/dl/<seq>/<seq>.vrs, or
#                                      PHVRS=<file>) or VRS=0 is given; e.g. RGB: the RGB camera is in the .vrs only
#                RP_VRS_CAL=<tokens>   appended to the profile's CAL when the run has its RGB camera: a .vrs file as
#                                      above and no RGB=0 on the command line; e.g. r2t2i2
#                RP_LATTAB=<file>      (relative to srif/profiles) EARTHLAT=<latitude of the recording, else the '*'
#                                      line> on a LaMAria recording; nothing elsewhere
#                RP_NEEDS_SEM=<p1,p2,..> keys starting with one of these prefixes are dropped when the run has no
#                                      label map (no SEMMASK or SEMLIVE on the command line or in the environment,
#                                      none from SRIF_SEM or SRIF_SEMLIVE); e.g. SKYEL: the profile switches the
#                                      elevation sky rule off because the label-map rule takes its place, and
#                                      without a label map run.sh's elevation rule stays
#   [ENV=val]  last, override everything (BIN=, MAXF=, OMP_NUM_THREADS=, OBSLOG=/dev/null, ...).
# Label maps (core/README.md, SEMMASK) from the environment, for any profile:
#   SRIF_SEM=<dir>       SEMMASK=<dir>/<seq>.sem when that file exists and SEMMASK is not given (command line or
#                        environment); otherwise nothing (the profile's label-map rule stays inactive)
#   SRIF_SEMDELAY=<n>    SEMDELAY=<n> unless SEMDELAY is given (command line or environment); either takes the place of
#                        the profile's SEMDELAY
#   SRIF_SEMLIVE=<cmd>   SEMLIVE=<cmd> (live label maps from a label-map server, tools/sem_server.py) when neither
#                        SEMMASK nor SEMLIVE is given (command line or environment) and SRIF_SEM gave no file
# Binary: BIN of the command line, else the default binary of run.sh (<bindir>/srif, tools/paths.sh).
# The resolved switches are printed to stderr before run.sh starts.
S=$(cd "$(dirname "$0")" && pwd); . $S/tools/paths.sh
[ $# -ge 3 ] || { sed -n '2,38p' "$0"; exit 2; }
prof=$1; tag=$2; seq=$3; shift 3
case $prof in */*|*.env) pf=$prof;; *) pf=$S/profiles/$prof.env;; esac
[ -s "$pf" ] || { echo "run_profile.sh: no profile $pf"; exit 2; }
kv=(); calmeandir=; needexpo=; lattab=; lamonly=; needsem=; needvrs=; vrscal=
while IFS= read -r ln || [ -n "$ln" ]; do
  ln=${ln%%#*}; ln=$(echo "$ln" | tr -d '[:space:]')
  [ -z "$ln" ] && continue
  case $ln in
    RP_CALMEANDIR=*) calmeandir=${ln#*=};;
    RP_NEEDS_EXPO=*) needexpo=${ln#*=};;
    RP_LATTAB=*) lattab=${ln#*=};;
    RP_LAMARIA_ONLY=*) lamonly=${ln#*=};;
    RP_NEEDS_SEM=*) needsem=${ln#*=};;
    RP_NEEDS_VRS=*) needvrs=${ln#*=};;
    RP_VRS_CAL=*) vrscal=${ln#*=};;
    RP_*) echo "run_profile.sh: unknown key $ln"; exit 2;;
    *=*) kv+=("$ln");;
    *) echo "run_profile.sh: not KEY=value: $ln"; exit 2;;
  esac
done < "$pf"
phdir=$LAMD/$seq/raw; bin=$SRIF_BINDIR/srif
semgiven=${SEMMASK:+1}; delgiven=${SEMDELAY:+1}; livegiven=${SEMLIVE:+1}; semfile=
vrsfile=${PHVRS:-}; vrs=${VRS:-}; rgb=1
for a in "$@"; do case $a in PHDIR=*) phdir=${a#*=};; BIN=*) bin=${a#*=};; SEMMASK=*) semgiven=1;; SEMDELAY=*) delgiven=1;; SEMLIVE=*) livegiven=1;; PHVRS=*) vrsfile=${a#*=};; VRS=*) vrs=${a#*=};; RGB=*) rgb=${a#*=};; esac; done
lam=0; lamaria $seq && lam=1
drop() { local p=$1 out=() x; for x in "${kv[@]}"; do case $x in $p*) ;; *) out+=("$x");; esac; done; kv=("${out[@]}"); }
note=()
if [ -n "$lamonly" ] && [ $lam = 0 ]; then
  for p in ${lamonly//,/ }; do drop $p; done; note+=("not LaMAria: $lamonly* off")
fi
if [ -n "$calmeandir" ]; then
  case $calmeandir in /*) t=$calmeandir/$seq.txt;; *) t=$WROOT/$calmeandir/$seq.txt;; esac
  if [ -s $t ]; then kv+=("CALMEAN=$t"); note+=("thermal table $calmeandir/$seq.txt")
  else drop CALMEAN; note+=("no thermal table: CALMEAN* dropped"); fi
fi
if [ -n "$needexpo" ]; then
  if [ -s $phdir/cam0/expo.csv ] && [ -s $phdir/cam1/expo.csv ]; then note+=("exposures: ${needexpo//,/* }* on")
  else for p in ${needexpo//,/ }; do drop $p; done; note+=("no expo.csv: ${needexpo//,/* }* off"); fi
fi
if [ -n "$needvrs$vrscal" ]; then
  # (the file run.sh takes: PHVRS, else the recording's own unless VRS=0)
  [ -z "$vrsfile" ] && [ "$vrs" != 0 ] && [ $lam = 1 ] && vrsfile=$LAMD/dl/$seq/$seq.vrs
  if [ -n "$vrsfile" ] && [ -s "$vrsfile" ]; then
    note+=(".vrs: ${needvrs//,/* }* on")
    if [ -n "$vrscal" ] && [ "$rgb" != 0 ]; then for i in "${!kv[@]}"; do case ${kv[$i]} in CAL=*) kv[$i]+=$vrscal;; esac; done; fi
  else for p in ${needvrs//,/ }; do drop $p; done; note+=("no .vrs: ${needvrs//,/* }* off"); fi
fi
if [ -n "$lattab" ]; then
  if [ $lam = 1 ]; then
    lat=$(awk -v s="$seq" '$1 == s {print $2; f = 1; exit} $1 == "*" {d = $2} END {if (!f && d != "") print d}' $S/profiles/$lattab)
    if [ -n "$lat" ]; then kv+=("EARTHLAT=$lat"); note+=("EARTHLAT=$lat"); else note+=("no latitude"); fi
  else note+=("not LaMAria: no latitude"); fi
fi
if [ -n "${SRIF_SEM:-}" ] && [ -z "$semgiven" ]; then
  if [ -d "$SRIF_SEM" ] && [ -s "$SRIF_SEM/$seq.sem" ]; then kv+=("SEMMASK=$SRIF_SEM/$seq.sem"); note+=("label maps $SRIF_SEM/$seq.sem"); semfile=1
  else note+=("no label maps $SRIF_SEM/$seq.sem"); fi
fi
if [ -n "${SRIF_SEMLIVE:-}" ] && [ -z "$semgiven" ] && [ -z "$livegiven" ] && [ -z "$semfile" ]; then
  kv+=("SEMLIVE=$SRIF_SEMLIVE"); note+=("live label maps SEMLIVE=$SRIF_SEMLIVE"); livegiven=1
fi
if [ -n "$needsem" ] && [ -z "$semgiven" ] && [ -z "$livegiven" ] && [ -z "$semfile" ]; then
  # the run has no label map: what the profile sets only because the label-map rule takes its place is dropped
  for p in ${needsem//,/ }; do drop $p; done; note+=("no label maps: ${needsem//,/* }* off")
fi
if [ -n "${SRIF_SEMDELAY:-}$delgiven" ]; then drop SEMDELAY; fi   # (a given delay replaces the profile's)
if [ -n "${SRIF_SEMDELAY:-}" ] && [ -z "$delgiven" ]; then kv+=("SEMDELAY=$SRIF_SEMDELAY"); note+=("SEMDELAY=$SRIF_SEMDELAY"); fi
echo "run_profile.sh $prof $seq: ${note[*]}; BIN=$bin; ${kv[*]}" >&2
exec $S/run.sh $tag $seq "${kv[@]}" BIN=$bin "$@"
