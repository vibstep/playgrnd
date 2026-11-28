#!/bin/bash
# get_tumvi.sh <seq> [<seq> ...] : download a TUM-VI sequence (the 512 x 512, 16-bit export in EuRoC layout) into
# <data>/tumvi/dataset-<seq>_512_16 (SRIF_DATA, default ~/data; tools/paths.sh). Sequences: room1..6, corridor1..5,
# magistrale1..6, outdoors1..8, slides1..3. A sequence already there is skipped.
# Source: https://vision.in.tum.de/tumvi/exported/euroc/512_16/dataset-<seq>_512_16.tar (TUMVI_URL overrides the
# folder). The archive is downloaded to <data>/tumvi/dl/<seq>/ (resumed when interrupted), its member list is checked
# (only plain files and directories under dataset-<seq>_512_16/), it is unpacked into a new directory of its own,
# moved into place and deleted. Nothing from it is executed.
S=$(cd "$(dirname "$0")" && pwd); . $S/tools/paths.sh
U=${TUMVI_URL:-https://vision.in.tum.de/tumvi/exported/euroc/512_16}
[ $# -ge 1 ] || { sed -n '2,8p' "$0"; exit 2; }
free_mb() { df -Pm "$1" | awk 'NR == 2 {print $4}'; }
rc=0
for s in "$@"; do
  case $s in room[1-6]|corridor[1-5]|magistrale[1-6]|outdoors[1-8]|slides[1-3]) ;; *) echo "$s: not a TUM-VI sequence name"; rc=1; continue;; esac
  n=dataset-${s}_512_16; d=$TUMD/$n
  [ -d $d/mav0 ] && { echo "$s: present ($d)"; continue; }
  dl=$TUMD/dl/$s; mkdir -p $dl
  if [ ! -f $dl/$n.tar.done ]; then
    len=$(curl -q -sfIL "$U/$n.tar" | tr -d '\r' | awk 'tolower($1) == "content-length:" {n = $2} END {print n + 0}')
    [ "$len" -gt 0 ] || { echo "$s: not found at $U/$n.tar"; rc=1; continue; }
    need=$(( len * 2 / 1048576 + 1024 )); have=$(free_mb $TUMD)
    [ $have -ge $need ] || { echo "$s: $have MB free in $TUMD, about $need MB needed (archive $((len / 1048576)) MB + its contents)"; rc=1; continue; }
    echo "$s: downloading $((len / 1048576)) MB from $U/$n.tar"
    curl -q -fL --retry 3 -C - -o $dl/$n.tar "$U/$n.tar" && touch $dl/$n.tar.done || { echo "$s: download failed (run again to resume)"; rc=1; continue; }
  fi
  # the member list: files, directories and relative symbolic links, all under dataset-<seq>_512_16/ (a link's target
  # too: the archive links dso/cam<k>/images to ../../mav0/cam<k>/data), no '..' in a name
  tar -tvf $dl/$n.tar > $dl/members.txt || { echo "$s: cannot read the archive"; rc=1; continue; }
  bad=$(awk -v p="$n/" '{t = substr($1, 1, 1); name = $6; if (t == "l") { if (NF != 8 || $7 != "->") {print; next} }
                          else if (NF != 6) {print; next}
                          if (t !~ /[-dl]/ || index(name, p) != 1 || name ~ /(^|\/)\.\.(\/|$)/) print}' $dl/members.txt | head -3)
  if [ -z "$bad" ]; then
    while read -r name target; do   # (a link's target, resolved from the link's folder, must stay inside the sequence)
      case $target in /*) bad="$name -> $target"; break;; esac
      r=$(realpath -m --relative-to=/ "/$(dirname "$name")/$target")
      case $r in $n/*) ;; *) bad="$name -> $target"; break;; esac
    done < <(awk 'substr($1, 1, 1) == "l" {print $6, $8}' $dl/members.txt)
  fi
  [ -z "$bad" ] || { echo "$s: unexpected members in the archive, not unpacked: $bad"; rc=1; continue; }
  x=$dl/unpack; [ -e $x ] && rm -r -- "$x"; mkdir $x
  tar -xf $dl/$n.tar -C $x --no-same-owner --no-same-permissions || { echo "$s: unpacking failed"; rc=1; continue; }
  [ -d $x/$n/mav0/cam0 ] && [ -s $x/$n/mav0/imu0/data.csv ] || { echo "$s: the archive holds no $n/mav0"; rc=1; continue; }
  mv $x/$n $TUMD/ && rmdir $x && rm $dl/$n.tar $dl/$n.tar.done $dl/members.txt && rmdir $dl && rmdir --ignore-fail-on-non-empty $TUMD/dl
  echo "$s: $d ($(( $(wc -l < $d/mav0/cam0/data.csv) - 1 )) images per camera)"
done
exit $rc
