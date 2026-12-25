# exact_t.awk -v d=<shift s> <mav0/cam0/data.csv> <trajectory> : the trajectory with each stamp replaced by the frame
# time (IMU clock) nearest to it, plus d
FNR == NR { if ($0 !~ /^#/) { split($0, a, ","); n++; t[n] = a[1] * 1e-9 } next }
{ while (j < n && t[j + 1] <= $1) j++
  b = j; if (j < n && (j == 0 || t[j + 1] - $1 < $1 - t[j])) b = j + 1
  e = t[b] - $1; if (e > 0.006 || e < -0.006) { bad++; next }
  $1 = sprintf("%.6f", t[b] + d); print }
END { if (bad) print bad " poses without a frame" > "/dev/stderr" }
