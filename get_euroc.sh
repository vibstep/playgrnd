#!/bin/bash
# get_euroc.sh <seq> [<seq> ...] : download a sequence of the EuRoC MAV dataset (stereo pair 752 x 480 at 20 Hz,
# pinhole cameras with radial-tangential distortion, inertial unit at 200 Hz, ground truth) into
# <data>/euroc/<seq>/mav0 (SRIF_DATA, default ~/data; tools/paths.sh). Sequences: MH_01_easy MH_02_easy MH_03_medium
# MH_04_difficult MH_05_difficult V1_01_easy V1_02_medium V1_03_difficult V2_01_easy V2_02_medium V2_03_difficult.
# A sequence already there is skipped.
# Source: the ETH Research Collection, https://doi.org/10.3929/ethz-b-000690084 (non-commercial use). The dataset
# is there as three archives (machine_hall.zip, vicon_room1.zip, vicon_room2.zip) which hold every sequence twice,
# as a zip and as a ROS bag. Only the sequence's own zip is fetched, by range requests into the archive
# (tools/zip_member.py: in parallel pieces, resumed when interrupted, checked against the archive's checksum). Its
# member list is checked (only plain files and directories under mav0/), it is unpacked into a new directory of
# its own, moved into place and deleted. Nothing from it is executed.
# EUROC_URL_<group>=<url> overrides the address of an archive (group: machine_hall, vicon_room1, vicon_room2).
S=$(cd "$(dirname "$0")" && pwd); . $S/tools/paths.sh
B=https://www.research-collection.ethz.ch/server/api/core/bitstreams
U_machine_hall=${EUROC_URL_machine_hall:-$B/7b2419c1-62b5-4714-b7f8-485e5fe3e5fe/content}; Z_machine_hall=12683729426
U_vicon_room1=${EUROC_URL_vicon_room1:-$B/02ecda9a-298f-498b-970c-b7c44334d880/content}; Z_vicon_room1=6042263426
U_vicon_room2=${EUROC_URL_vicon_room2:-$B/ea12bc01-3677-4b4c-853d-87c7870b8c44/content}; Z_vicon_room2=6013384949
[ $# -ge 1 ] || { sed -n '2,13p' "$0"; exit 2; }
free_mb() { df -Pm "$1" | awk 'NR == 2 {print $4}'; }
rc=0
for s in "$@"; do
  case $s in
    MH_0[12]_easy|MH_03_medium|MH_0[45]_difficult) g=machine_hall;;
    V1_01_easy|V1_02_medium|V1_03_difficult) g=vicon_room1;;
    V2_01_easy|V2_02_medium|V2_03_difficult) g=vicon_room2;;
    *) echo "$s: not a EuRoC sequence name"; rc=1; continue;;
  esac
  d=$EURD/$s
  [ -d $d/mav0 ] && { echo "$s: present ($d)"; continue; }
  dl=$EURD/dl/$s; mkdir -p $dl
  have=$(free_mb $EURD); [ $have -ge 5000 ] || { echo "$s: $have MB free in $EURD, about 5000 MB needed"; rc=1; continue; }
  u=U_$g; z=Z_$g
  if [ ! -f $dl/$s.zip ]; then
    echo "$s: downloading $g/$s/$s.zip from ${!u}"
    python3 $S/tools/zip_member.py "${!u}" $g/$s/$s.zip $dl/$s.zip --size ${!z} --conn ${EUROC_CONN:-6} || { echo "$s: download failed (run again to go on)"; rc=1; continue; }
  fi
  # the member list: plain files and directories under mav0/ only (and the notes a Mac leaves: not unpacked)
  unzip -Z1 $dl/$s.zip > $dl/members.txt 2>/dev/null || { echo "$s: cannot read the archive"; rc=1; continue; }
  bad=$(grep -v -E '^(__MACOSX/|.*\.DS_Store$)' $dl/members.txt | awk '$0 !~ /^mav0\// || $0 ~ /(^|\/)\.\.(\/|$)/' | head -3)
  [ -z "$bad" ] || { echo "$s: unexpected members in the archive, not unpacked: $bad"; rc=1; continue; }
  [ -z "$(unzip -Z $dl/$s.zip 2>/dev/null | awk 'substr($1, 1, 1) == "l"' | head -1)" ] || { echo "$s: the archive holds links, not unpacked"; rc=1; continue; }
  x=$dl/unpack; [ -e $x ] && rm -r -- "$x"; mkdir $x
  unzip -q -o $dl/$s.zip 'mav0/*' -x '*.DS_Store' -d $x || { echo "$s: unpacking failed"; rc=1; continue; }
  [ -d $x/mav0/cam0/data ] && [ -s $x/mav0/imu0/data.csv ] && [ -s $x/mav0/cam0/sensor.yaml ] || { echo "$s: the archive holds no mav0 with cam0 and imu0"; rc=1; continue; }
  mkdir -p $d && mv $x/mav0 $d/ && rmdir $x && rm $dl/$s.zip $dl/members.txt && rmdir $dl && rmdir --ignore-fail-on-non-empty $EURD/dl
  echo "$s: $d ($(( $(wc -l < $d/mav0/cam0/data.csv) - 1 )) images per camera)"
done
exit $rc
