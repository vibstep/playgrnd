# uzhfpv_submit.awk <seq>/times.txt <trajectory> : the estimator's trajectory of a UZH-FPV sequence in the format of
# the dataset's ground truth and of its leader board, "timestamp tx ty tz qx qy qz qw" (the pose of the IMU), with
# the stamps the dataset gives the images.
# Two things change in the first column. The estimator runs on the IMU's clock (get_uzhfpv.sh: image time = camera
# stamp + Kalibr's timeshift_cam_imu) and writes its times with 12 significant digits, 10 ms at these epoch times;
# the ground truth's stamps are on the camera's clock (docs/reports/uzhfpv.md, "The clock of the ground truth"). Each
# pose is therefore given the stamp of its frame as distributed: the frame of times.txt ("id t_cam[s] t_imu[ns]
# file") whose IMU time is nearest to the pose's (frames are 33 ms apart), -v clock=imu: that IMU time instead.
FNR == NR { if ($0 !~ /^#/ && NF >= 3) { n++; tc[n] = $2; ti[n] = $3 * 1e-9 } next }
/^#/ || NF < 8 { next }
{ while (j < n && ti[j + 1] <= $1) j++
  b = j; if (j < n && (j == 0 || ti[j + 1] - $1 < $1 - ti[j])) b = j + 1
  e = ti[b] - $1; if (e > 0.006 || e < -0.006) { bad++; next }
  if (!hdr++) print "# timestamp tx ty tz qx qy qz qw"
  printf "%s %s %s %s %s %s %s %s\n", (clock == "imu" ? sprintf("%.9f", ti[b]) : tc[b]), $2, $3, $4, $6, $7, $8, $5 }
END { if (bad) print bad " poses without a frame in times.txt" > "/dev/stderr" }
