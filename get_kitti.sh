#!/bin/bash
# get_kitti.sh <date>_drive_<id> [...] : download one drive of the KITTI raw dataset (e.g. 2011_09_30_drive_0027)
# and write it in EuRoC layout into <data>/euroc/kitti_<date>_<id>/mav0 (SRIF_DATA, default ~/data; tools/paths.sh),
# where tracks.sh, run.sh and view.sh find it under the name kitti_<date>_<id>.
# Taken: the "unsynced + unrectified" archive of the drive (the only one with the inertial samples at 100 Hz) and
# the calibration of its day. Of the archive only the two grey cameras and the inertial unit are unpacked, into
# <data>/kitti/raw/<date>/; tools/kitti_prep.py then writes the EuRoC layout (images as links into that folder).
# Source: https://s3.eu-central-1.amazonaws.com/avg-kitti/raw_data (KITTI_URL overrides it); the dataset's licence
# is CC BY-NC-SA 3.0 (https://www.cvlibs.net/datasets/kitti). A drive already there is skipped. The archives' member
# lists are checked (plain files and directories under <date>/ only); nothing from them is executed.
S=$(cd "$(dirname "$0")" && pwd); . $S/tools/paths.sh
U=${KITTI_URL:-https://s3.eu-central-1.amazonaws.com/avg-kitti/raw_data}
KD=$SRIF_DATA/kitti/raw
[ $# -ge 1 ] || { sed -n '2,10p' "$0"; exit 2; }
free_mb() { df -Pm "$1" | awk 'NR == 2 {print $4}'; }
checked() {   # <zip> <date>: only plain files and directories under <date>/
  [ -z "$(unzip -Z1 "$1" 2>/dev/null | awk -v p="$2/" 'index($0, p) != 1 || $0 ~ /(^|\/)\.\.(\/|$)/' | head -1)" ] &&
  [ -z "$(unzip -Z "$1" 2>/dev/null | awk 'substr($1, 1, 1) == "l"' | head -1)" ] && unzip -Z1 "$1" > /dev/null 2>&1
}
rc=0
for s in "$@"; do
  case $s in 20[0-9][0-9]_[0-9][0-9]_[0-9][0-9]_drive_[0-9][0-9][0-9][0-9]) ;; *) echo "$s: not a drive name (<date>_drive_<id>)"; rc=1; continue;; esac
  date=${s%_drive_*}; id=${s##*_drive_}; n=kitti_${date}_$id
  [ -d $EURD/$n/mav0 ] && { echo "$s: present ($EURD/$n)"; continue; }
  mkdir -p $KD/dl
  if [ ! -s $KD/$date/calib_cam_to_cam.txt ]; then
    curl -q -sS -fL --retry 3 -o $KD/dl/${date}_calib.zip "$U/${date}_calib.zip" || { echo "$s: no calibration at $U/${date}_calib.zip"; rc=1; continue; }
    checked $KD/dl/${date}_calib.zip $date || { echo "$s: unexpected members in the calibration archive"; rc=1; continue; }
    unzip -q -o $KD/dl/${date}_calib.zip -d $KD && rm $KD/dl/${date}_calib.zip
  fi
  if [ ! -d $KD/$date/${s}_extract/oxts/data ]; then
    z=$KD/dl/${s}_extract.zip
    if [ ! -f $z.done ]; then
      len=$(curl -q -sfIL "$U/$s/${s}_extract.zip" | tr -d '\r' | awk 'tolower($1) == "content-length:" {n = $2} END {print n + 0}')
      [ "$len" -gt 0 ] || { echo "$s: not found at $U/$s/${s}_extract.zip"; rc=1; continue; }
      need=$(( len * 2 / 1048576 + 1024 )); have=$(free_mb $KD)
      [ $have -ge $need ] || { echo "$s: $have MB free in $KD, about $need MB needed"; rc=1; continue; }
      echo "$s: downloading $((len / 1048576)) MB from $U/$s/${s}_extract.zip"
      curl -q -sS -fL --retry 3 -C - -o $z "$U/$s/${s}_extract.zip" && touch $z.done || { echo "$s: download failed (run again to resume)"; rc=1; continue; }
    fi
    checked $z $date || { echo "$s: unexpected members in the archive, not unpacked"; rc=1; continue; }
    unzip -q -o $z "$date/${s}_extract/image_00/*" "$date/${s}_extract/image_01/*" "$date/${s}_extract/oxts/*" -d $KD || { echo "$s: unpacking failed"; rc=1; continue; }
    rm $z $z.done
  fi
  rmdir --ignore-fail-on-non-empty $KD/dl 2>/dev/null
  python3 $S/tools/kitti_prep.py $KD/$date $id $EURD/$n || { echo "$s: cannot write the EuRoC layout"; rm -rf $EURD/$n; rc=1; continue; }
done
exit $rc
