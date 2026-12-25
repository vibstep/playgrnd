#!/bin/bash
# get_uzhfpv.sh <seq> [<seq> ...] [TD=<s>] [KEEP=1] : download a UZH-FPV sequence (the Snapdragon Flight recording:
# stereo fisheye 640 x 480 at 30 Hz, global shutter, IMU at 500 Hz; the dataset's text format) with its calibration
# and convert it to the layout the tracker and the estimator read (the one of TUM-VI), in <data>/uzhfpv/<seq>
# (SRIF_DATA, default ~/data; tools/paths.sh). Sequences: indoor_forward_<n>, indoor_45_<n>, outdoor_forward_<n>,
# outdoor_45_<n> as on https://fpv.ifi.uzh.ch/datasets/ (with public ground truth: indoor_forward 3 5 6 7 9 10,
# indoor_45 2 4 9 12 13 14, outdoor_forward 1 3 5, outdoor_45 1). A sequence already there is skipped.
#
#   <seq>/mav0/cam0/data.csv, cam1/data.csv  "t_ns,file": the image times in the IMU's clock, i.e. the camera stamp
#                                            plus Kalibr's timeshift_cam_imu of the left camera (t_imu = t_cam + shift,
#                                            about -8 ms); TD=<s> takes another shift. Both cameras: the same lines
#         mav0/cam0/data/<t_ns>.png, cam1/data/<t_ns>.png   the images, named by the left camera's own stamp
#         mav0/imu0/data.csv                 "t_ns,wx,wy,wz,ax,ay,az" (rad/s, m/s2)
#         mav0/mocap0/data.csv               "t_ns,px,py,pz,qw,qx,qy,qz": the ground truth (pose of the IMU), when public,
#                                            on the IMU's clock: its stamps are on the camera's (stamp + the shift)
#         groundtruth.txt                    the ground truth as distributed ("t tx ty tz qx qy qz qw"; camera's clock)
#         dso/camchain.yaml, imu_config.yaml Kalibr's camera-IMU chain and IMU noise file of the sequence's rig
#         kb.txt                             the two cameras' Kannala-Brandt lines "fx fy cx cy k1 k2 k3 k4" (PHCAL)
#         times.txt                          "id t_cam_s t_ns file": the stamps as distributed (to shift again: TD)
#
# Sources: https://rpg.ifi.uzh.ch/datasets/uzh-fpv-newer-versions/v3/<seq>_snapdragon[_with_gt].zip and
# https://rpg.ifi.uzh.ch/datasets/uzh-fpv/calib/<rig>_calib_snapdragon.zip (UZHFPV_URL, UZHFPV_CAL override the
# folders). The archive is downloaded to <data>/uzhfpv/dl/ (resumed when interrupted), its member list is checked
# (only the four text files and img/image_<0|1>_<n>.png), it is unpacked into a new directory of its own (anything
# but plain files and folders there, a link for one, is refused), converted, and deleted (KEEP=1 keeps the archive).
# Nothing from it is executed. License of the data: CC BY-NC-SA 3.0.
S=$(cd "$(dirname "$0")" && pwd); . $S/tools/paths.sh
U=${UZHFPV_URL:-https://rpg.ifi.uzh.ch/datasets/uzh-fpv-newer-versions/v3}
C=${UZHFPV_CAL:-https://rpg.ifi.uzh.ch/datasets/uzh-fpv/calib}
seqs=(); TD=; KEEP=
for a in "$@"; do case $a in TD=*) TD=${a#TD=};; KEEP=*) KEEP=${a#KEEP=};; *) seqs+=("$a");; esac; done
[ ${#seqs[@]} -ge 1 ] || { sed -n '2,25p' "$0"; exit 2; }
free_mb() { df -Pm "$1" | awk 'NR == 2 {print $4}'; }
# ylist <yaml> <cam0|cam1> <key> : the numbers of the list `key: [..]` of that camera's section
ylist() { awk -v c="$2:" '$1 == "cam0:" || $1 == "cam1:" {on = ($1 == c)} on' "$1" | tr '\n' ' ' | sed -n "s/.*$3: *\[\([^]]*\)\].*/\1/p" | tr ',' ' '; }
fetch() { # <url> <file> : download with resume; <file>.done marks a complete one
  [ -f "$2.done" ] && return 0
  curl -q -fL --retry 3 -C - -o "$2" "$1" && touch "$2.done"
}
rc=0
mkdir -p $UZHD/dl
for s in "${seqs[@]}"; do
  case $s in indoor_forward_[0-9]*|indoor_45_[0-9]*|outdoor_forward_[0-9]*|outdoor_45_[0-9]*) ;; *) echo "$s: not a UZH-FPV sequence name"; rc=1; continue;; esac
  case ${s##*_} in *[!0-9]*) echo "$s: not a UZH-FPV sequence name"; rc=1; continue;; esac
  rig=${s%_*}; d=$UZHD/$s
  [ -d $d/mav0 ] && { echo "$s: present ($d)"; continue; }
  # (a folder left empty by an interrupted run is in the way of the conversion's last step)
  [ -e $d ] && ! rmdir $d 2>/dev/null && { echo "$s: $d exists and holds no mav0: remove it to convert the sequence again"; rc=1; continue; }
  # calibration of the rig
  cz=$UZHD/dl/${rig}_calib_snapdragon.zip
  fetch "$C/${rig}_calib_snapdragon.zip" $cz || { echo "$s: no calibration at $C/${rig}_calib_snapdragon.zip"; rc=1; continue; }
  cy=$(unzip -Z1 $cz | grep -E "^${rig}_calib_snapdragon/camchain-imucam-[^/]*\.yaml$" | head -1)
  iy=$(unzip -Z1 $cz | grep -E "^${rig}_calib_snapdragon/imu\.yaml$" | head -1)
  [ -n "$cy" ] && [ -n "$iy" ] || { echo "$s: the calibration archive holds no camchain-imucam yaml / imu.yaml"; rc=1; continue; }
  x=$UZHD/dl/$s.unpack
  if [ ! -f $x/.ok ]; then
    z=; for n in ${s}_snapdragon_with_gt ${s}_snapdragon; do
      if [ -f $UZHD/dl/$n.zip.done ] || curl -q -sfIL "$U/$n.zip" > /dev/null; then z=$n; break; fi
    done
    [ -n "$z" ] || { echo "$s: not found at $U/${s}_snapdragon[_with_gt].zip"; rc=1; continue; }
    if [ ! -f $UZHD/dl/$z.zip.done ]; then
      len=$(curl -q -sfIL "$U/$z.zip" | tr -d '\r' | awk 'tolower($1) == "content-length:" {n = $2} END {print n + 0}')
      need=$(( len * 2 / 1048576 + 1024 )); have=$(free_mb $UZHD)
      [ $have -ge $need ] || { echo "$s: $have MB free in $UZHD, about $need MB needed"; rc=1; continue; }
      echo "$s: downloading $((len / 1048576)) MB from $U/$z.zip"
    fi
    fetch "$U/$z.zip" $UZHD/dl/$z.zip || { echo "$s: download failed (run again to resume)"; rc=1; continue; }
    bad=$(unzip -Z1 $UZHD/dl/$z.zip | grep -v -E '^(groundtruth\.txt|imu\.txt|left_images\.txt|right_images\.txt|img/|img/image_[01]_[0-9]+\.png)$' | head -3)
    [ -z "$bad" ] || { echo "$s: unexpected members in the archive, not unpacked: $bad"; rc=1; continue; }
    [ -e $x ] && rm -r -- "$x"; mkdir $x
    unzip -q $UZHD/dl/$z.zip -d $x || { echo "$s: unpacking failed"; rc=1; continue; }
    odd=$(find $x ! -type f ! -type d -print -quit)
    [ -z "$odd" ] || { echo "$s: the archive holds something that is neither a file nor a folder, not converted: $odd"; rm -r -- "$x"; rc=1; continue; }
    touch $x/.ok
    [ "$KEEP" = 1 ] || rm -f $UZHD/dl/$z.zip $UZHD/dl/$z.zip.done
  fi
  [ -s $x/imu.txt ] && [ -s $x/left_images.txt ] && [ -s $x/right_images.txt ] || { echo "$s: the archive holds no imu.txt / left_images.txt / right_images.txt"; rc=1; continue; }
  t=$UZHD/dl/$s.tmp; [ -e $t ] && rm -r -- "$t"; mkdir -p $t/mav0/cam0/data $t/mav0/cam1/data $t/mav0/imu0 $t/dso
  unzip -p $cz "$cy" > $t/dso/camchain.yaml; unzip -p $cz "$iy" > $t/dso/imu_config.yaml
  for c in cam0 cam1; do echo "$(ylist $t/dso/camchain.yaml $c intrinsics) $(ylist $t/dso/camchain.yaml $c distortion_coeffs)"; done > $t/kb.txt
  [ "$(awk 'NF == 8' $t/kb.txt | wc -l)" = 2 ] || { echo "$s: cannot read the cameras' intrinsics from $cy"; rc=1; continue; }
  td=${TD:-$(awk '$1 == "timeshift_cam_imu:" {print $2; exit}' $t/dso/camchain.yaml)}
  [ -n "$td" ] || { echo "$s: no timeshift_cam_imu in $cy (give TD=<s>)"; rc=1; continue; }
  echo "$td" > $t/timeshift.txt
  # image pairs by stamp (the two lists' ids are one image apart in some sequences, indoor_forward_10): a left image
  # and the right image within 1 ms of it; the left stamp names both files; an image without a partner is left out
  awk -v td="$td" '
    FNR == 1 {f++} /^#/ || NF < 3 {next}
    $3 !~ /^img\/image_[01]_[0-9]+\.png$/ {next}
    f == 1 {n++; il[n] = $1; tl[n] = $2; nl[n] = $3; next}
    {m++; tr[m] = $2; nr[m] = $3}
    END {j = 1
         for (i = 1; i <= n && m > 0; i++) {
           while (j < m && tr[j] < tl[i] - 1e-3) j++
           e = tl[i] - tr[j]; if (e > 1e-3 || e < -1e-3) continue
           printf "%s %.9f %.0f %.0f %s %s\n", il[i], tl[i], (tl[i] + td) * 1e9, tl[i] * 1e9, nl[i], nr[j]}}' $x/left_images.txt $x/right_images.txt | sort -n -k3,3 > $t/pairs.txt
  [ -s $t/pairs.txt ] || { echo "$s: no image pairs"; rc=1; continue; }
  miss=0
  while read -r id tc tn fn l r; do
    if [ -f $x/$l ] && [ -f $x/$r ]; then mv $x/$l $t/mav0/cam0/data/$fn.png; mv $x/$r $t/mav0/cam1/data/$fn.png; else miss=$((miss + 1)); fi
  done < $t/pairs.txt
  { echo "#timestamp [ns],filename"; awk '{printf "%s,%s.png\n", $3, $4}' $t/pairs.txt; } > $t/mav0/cam0/data.csv
  cp $t/mav0/cam0/data.csv $t/mav0/cam1/data.csv
  { echo "# id t_cam[s] t_imu[ns] file (t_imu = t_cam + $td)"; awk '{printf "%s %s %s %s.png\n", $1, $2, $3, $4}' $t/pairs.txt; } > $t/times.txt
  { echo "#timestamp [ns],w_RS_S_x [rad s^-1],w_RS_S_y [rad s^-1],w_RS_S_z [rad s^-1],a_RS_S_x [m s^-2],a_RS_S_y [m s^-2],a_RS_S_z [m s^-2]"
    awk '!/^#/ && NF >= 8 {printf "%.0f,%s,%s,%s,%s,%s,%s\n", $2 * 1e9, $3, $4, $5, $6, $7, $8}' $x/imu.txt; } > $t/mav0/imu0/data.csv
  gt="no public ground truth"
  if [ -s $x/groundtruth.txt ]; then
    mkdir $t/mav0/mocap0; cp $x/groundtruth.txt $t/groundtruth.txt
    { echo "#timestamp [ns],p_RS_R_x [m],p_RS_R_y [m],p_RS_R_z [m],q_RS_w [],q_RS_x [],q_RS_y [],q_RS_z []"
      awk -v td="$td" '!/^#/ && NF >= 8 {printf "%.0f,%s,%s,%s,%s,%s,%s,%s\n", ($1 + td) * 1e9, $2, $3, $4, $8, $5, $6, $7}' $x/groundtruth.txt; } > $t/mav0/mocap0/data.csv
    gt="ground truth $(awk '!/^#/ && NF >= 8 {if (!n++) a = $1; b = $1} END {printf "%.1f s", b - a}' $x/groundtruth.txt)"
  fi
  rm $t/pairs.txt
  mv $t $d && rm -r -- "$x"
  rmdir --ignore-fail-on-non-empty $UZHD/dl 2>/dev/null
  echo "$s: $d ($(( $(wc -l < $d/mav0/cam0/data.csv) - 1 )) image pairs$([ $miss -gt 0 ] && echo ", $miss without file"), $(( $(wc -l < $d/mav0/imu0/data.csv) - 1 )) IMU samples, time shift $td s, $gt)"
done
exit $rc
