#!/bin/bash
# get_lamaria.sh <seq> [<seq> ...] : download a LaMAria recording and prepare it for the estimator, without Python.
# Into <data>/lamaria (SRIF_DATA, default ~/data; tools/paths.sh):
#   dl/<seq>/<seq>.vrs              the recording (raw_data/<set>/<seq>.vrs; 0.9 - 10 GB; resumed when interrupted)
#   <seq>/aria_calibration.json     the benchmark's calibration file (aria_calibrations/<set>/<seq>.json)
#   <seq>/pgt.txt                   pseudo ground truth (ground_truth/pseudo_dense/<seq>.txt; training recordings)
#   <seq>/control_points.json       surveyed control points (ground_truth/sparse/<seq>.json; the training recordings
#                                   R_11_5cp, R_12_10cp, R_13_15cp and sequence_*: what the official score needs)
#   <seq>/raw/                      `srif-vrs prep <vrs> <seq> --imu1`: camera calibration, image stamps, exposures,
#                                   inertial samples with the factory calibration applied, ground truth as mocap0
# from https://cvg-data.inf.ethz.ch/lamaria (LAMARIA_URL overrides it); <set> is training or test (found by asking
# the server). Files already there are kept. Test recordings have no public ground truth. The training recordings:
# R_01_easy .. R_07_medium, R_08_hard .. R_10_hard, R_11_5cp, R_12_10cp, R_13_15cp, sequence_1_19, 1_20, 2_11, 2_12,
# 3_17, 3_18, 4_10, 4_11, 5_11, 5_12. Binary: <bindir>/srif-vrs (built with the VRS library, README.md "Build").
S=$(cd "$(dirname "$0")" && pwd); . $S/tools/paths.sh
U=${LAMARIA_URL:-https://cvg-data.inf.ethz.ch/lamaria}
[ $# -ge 1 ] || { sed -n '2,15p' "$0"; exit 2; }
P=$SRIF_BINDIR/srif-vrs
[ -x $P ] || { echo "get_lamaria.sh: no $P (README.md, \"Build\")"; exit 1; }
free_mb() { df -Pm "$1" | awk 'NR == 2 {print $4}'; }
size() { curl -q -sfIL "$1" | tr -d '\r' | awk 'tolower($1) == "content-length:" {n = $2} END {print n + 0}'; }
small() {  # small <url> <file>: download once, through a .part file; false when the server has none
  [ -s "$2" ] && return 0
  curl -q -sfL -o "$2.part" "$1" && mv "$2.part" "$2" || { rm -f "$2.part"; return 1; }
}
rc=0
for s in "$@"; do
  case $s in R_[0-9][0-9]_*|sequence_[0-9]*_[0-9]*) ;; *) echo "$s: not a LaMAria recording name"; rc=1; continue;; esac
  mkdir -p $LAMD/dl/$s $LAMD/$s
  V=$LAMD/dl/$s/$s.vrs; set=
  for c in training test; do len=$(size $U/raw_data/$c/$s.vrs); [ "$len" -gt 0 ] && { set=$c; break; }; done
  [ -n "$set" ] || { [ -f $V.done ] && set=training; }
  [ -n "$set" ] || { echo "$s: not found under $U/raw_data/{training,test}/"; rc=1; continue; }
  if [ ! -f $V.done ]; then
    have=$(free_mb $LAMD); need=$(( len / 1048576 + 1024 ))
    [ $have -ge $need ] || { echo "$s: $have MB free in $LAMD, about $need MB needed"; rc=1; continue; }
    echo "$s: downloading $((len / 1048576)) MB ($set) from $U/raw_data/$set/$s.vrs"
    curl -q -fL --retry 3 -C - -o $V $U/raw_data/$set/$s.vrs && touch $V.done || { echo "$s: download failed (run again to resume)"; rc=1; continue; }
  fi
  small $U/aria_calibrations/$set/$s.json $LAMD/$s/aria_calibration.json || echo "$s: no calibration file on the server"
  if [ $set = training ]; then
    small $U/ground_truth/pseudo_dense/$s.txt $LAMD/$s/pgt.txt || echo "$s: no pseudo ground truth on the server"
    small $U/ground_truth/sparse/$s.json $LAMD/$s/control_points.json || echo "$s: no control points published (no official score; the trajectory error against pgt.txt is computed)"
  fi
  if [ ! -s $LAMD/$s/raw/aria_cal.txt ] || [ ! -s $LAMD/$s/raw/imu0/data.csv ]; then
    if $G $P prep $V $LAMD/$s --imu1 > $LAMD/$s/prep.log 2>&1; then echo "$s: $(tail -1 $LAMD/$s/prep.log)"
    else echo "$s: srif-vrs prep failed ($LAMD/$s/prep.log; remove $LAMD/$s/raw before trying again):"; tail -3 $LAMD/$s/prep.log; rc=1; continue; fi
  fi
  echo "$s: $LAMD/$s ready: $(( $(wc -l < $LAMD/$s/raw/cam0/data.csv) )) images per camera$([ -s $LAMD/$s/pgt.txt ] && echo ", ground truth $(wc -l < $LAMD/$s/pgt.txt) poses")$([ -s $LAMD/$s/control_points.json ] && echo ", control points")"
done
exit $rc
