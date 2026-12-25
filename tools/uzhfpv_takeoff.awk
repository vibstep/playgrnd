# uzhfpv_takeoff.awk : from imu0/data.csv ("t_ns,wx,wy,wz,ax,ay,az"), the end of the last second at rest before the
# flight, in seconds after the first sample (tracks.sh FLIGHT=1: the tracker starts there, its initial attitude and
# gyroscope bias from that second). Windows of 1 s every 0.25 s; "flying": the sd of the accelerometer's norm above
# FLY (2.5 m/s2: the motors' vibration) in at least 80 % of the windows of the next 5 s; "at rest": that sd below
# REST_A (0.12 m/s2) and the sd of each gyroscope axis below REST_G (0.01 rad/s). Prints "<seconds> <t of the
# take-off window> <end of the flight>" (the end of the last window above FLY that closes 5 s of which 80 % are) or
# nothing when no flight or no rest before it is found. -v dbg=1 lists the windows.
BEGIN { FS = ","; if (FLY == "") FLY = 2.5; if (REST_A == "") REST_A = 0.12; if (REST_G == "") REST_G = 0.01 }
/^#/ || NF < 7 { next }
{ n++; t[n] = $1 * 1e-9; an[n] = sqrt($5 * $5 + $6 * $6 + $7 * $7); gx[n] = $2; gy[n] = $3; gz[n] = $4 }
function sd(a, i0, i1,   i, s, q, m) { s = 0; q = 0; m = i1 - i0 + 1; for (i = i0; i <= i1; i++) { s += a[i]; q += a[i] * a[i] } s /= m; q = q / m - s * s; return q > 0 ? sqrt(q) : 0 }
END {
  if (n < 1000) exit
  nw = 0; j0 = 1
  for (ts = t[1]; ts + 1 <= t[n]; ts += 0.25) {
    while (j0 < n && t[j0] < ts) j0++
    j1 = j0; while (j1 < n && t[j1 + 1] <= ts + 1) j1++
    if (j1 - j0 < 100) continue
    nw++; we[nw] = ts + 1; sa[nw] = sd(an, j0, j1); g = sd(gx, j0, j1); h = sd(gy, j0, j1); if (h > g) g = h; h = sd(gz, j0, j1); if (h > g) g = h; sg[nw] = g
    if (dbg) printf "%.2f acc sd %.3f gyro sd %.4f\n", we[nw] - t[1], sa[nw], sg[nw]
  }
  for (k = 1; k + 20 <= nw; k++) {
    if (sa[k] <= FLY) continue
    c = 0; for (i = k; i < k + 20; i++) if (sa[i] > FLY) c++
    if (c >= 16) { fly = k; break }
  }
  if (!fly) exit
  land = fly + 19
  for (k = nw; k >= fly + 19; k--) {
    if (sa[k] <= FLY) continue
    c = 0; for (i = k - 19; i <= k; i++) if (sa[i] > FLY) c++
    if (c >= 16) { land = k; break }
  }
  for (k = fly - 1; k >= 1; k--) if (sa[k] < REST_A && sg[k] < REST_G) { printf "%.2f %.2f %.2f\n", we[k] - t[1], we[fly] - 1 - t[1], we[land] - t[1]; exit }
}
