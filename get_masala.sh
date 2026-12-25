#!/bin/bash
# get_masala.sh <rec> [<rec> ...] [TD=<ms>] : prepare a recording of the FGI Masala Stereo-Visual-Inertial Dataset
# 2021 (George et al., Drones 2023, 7, 36: a drone over fields and forest, a stereo pair looking down, 612 x 512 at
# 16 Hz, IMU at 100 Hz; CC BY 4.0; https://doi.org/10.23729/f4c5d2d0-eddb-40a1-89ce-601c252dab35): convert it
# (tools/masala_convert.py, which has the layout and what the conversion does) to <data>/flight/masala_<rec>
# (SRIF_DATA, default ~/data; tools/paths.sh), the name tracks.sh and run.sh take. Recordings: <height above the
# ground in m>_<speed in m/s>, 40 60 80 100 by 2 3 4 (60_4). A recording already there is skipped.
#
# The files are not downloaded here: the dataset's download service (Fairdata; the page behind the DOI above, tab
# "Data") gives each file through a link made for one download, and since December 2026 asks the browser to solve a
# challenge for it. Take them by hand into <data>/masala/dl/ under their own names:
#   bag files/<rec>.bag (2.3 to 3.2 GB), ground truth/<rec>.txt,
#   sensor parameters/imu.yaml, left_camera.yaml, right_camera.yaml (once for all recordings)
# TD=<ms>: the time between an exposure and its stamp (masala_convert.py, "Times"). Without it: the value measured
# on the recording with tools/flight_td.py where that was done (40_4: 17.9, 60_4: 18.3, 100_4: 18.2), otherwise the
# converter's 18.1. Needs python3 (standard library only). Nothing of a bag is executed.
S=$(cd "$(dirname "$0")" && pwd); . $S/tools/paths.sh
recs=(); TD=
for a in "$@"; do case $a in TD=*) TD=${a#TD=};; *) recs+=("$a");; esac; done
[ ${#recs[@]} -ge 1 ] || { sed -n '2,16p' "$0"; exit 2; }
D=$SRIF_DATA/masala/dl; mkdir -p $D $FLYD
rc=0
for r in "${recs[@]}"; do
  case $r in [0-9][0-9]_[0-9]|[0-9][0-9][0-9]_[0-9]) ;; *) echo "$r: not a recording name (<height>_<speed>: 60_4)"; rc=1; continue;; esac
  d=$FLYD/masala_$r
  # (convert.log is the last file the converter writes)
  [ -s $d/convert.log ] && { echo "masala_$r: present ($d)"; continue; }
  miss=; for f in $r.bag $r.txt imu.yaml left_camera.yaml right_camera.yaml; do [ -s $D/$f ] || miss="$miss $f"; done
  if [ -n "$miss" ]; then
    echo "masala_$r: not in $D:$miss"
    echo "  (from the dataset's page, https://doi.org/10.23729/f4c5d2d0-eddb-40a1-89ce-601c252dab35, tab \"Data\":"
    echo "   bag files/$r.bag, ground truth/$r.txt, sensor parameters/*.yaml)"
    rc=1; continue
  fi
  td=$TD; [ -n "$td" ] || case $r in 40_4) td=17.9;; 60_4) td=18.3;; 100_4) td=18.2;; esac
  python3 -I -B $S/tools/masala_convert.py $D/$r.bag $D/$r.txt $D/imu.yaml $D/left_camera.yaml $D/right_camera.yaml $d ${td:+TD=$td} |
    sed "s/^/masala_$r: /" | cut -c1-200
  [ -s $d/convert.log ] || { echo "masala_$r: the conversion failed"; rc=1; }
done
exit $rc
