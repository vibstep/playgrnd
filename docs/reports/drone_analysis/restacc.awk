# gyro and accelerometer means over the quietest second before the take-off and the quietest second after the landing
# (-v r=<rest end> -v ld=<landing>, seconds after the first sample): 1 s windows every 0.25 s, quiet = smallest gyro sd
BEGIN { FS = "," } /^#/ { next }
{ n++; t[n] = $1 * 1e-9 - (n == 1 ? 0 : 0); if (n == 1) t0 = $1 * 1e-9; u[n] = $1 * 1e-9 - t0; for (k = 1; k <= 6; k++) v[n, k] = $(k + 1) }
function win(a, b,   i, k, c, s, q, sd, m) { c = 0; for (k = 1; k <= 6; k++) { s[k] = 0; q[k] = 0 }
  for (i = 1; i <= n; i++) if (u[i] > a && u[i] <= b) { c++; for (k = 1; k <= 6; k++) { s[k] += v[i, k]; q[k] += v[i, k] ^ 2 } }
  if (c < 300) return -1; sd = 0; for (k = 1; k <= 3; k++) { m = s[k] / c; sd += q[k] / c - m * m }
  for (k = 1; k <= 6; k++) M[k] = s[k] / c; return sqrt(sd) }
END { bs = -1; for (a = (r > 6 ? r - 6 : 0); a + 1 <= r + 0.01; a += 0.25) { s = win(a, a + 1); if (s >= 0 && (bs < 0 || s < bs)) { bs = s; ba = a; for (k = 1; k <= 6; k++) B[k] = M[k] } }
  as = -1; for (a = ld + 0.5; a + 1 <= u[n]; a += 0.25) { s = win(a, a + 1); if (s >= 0 && (as < 0 || s < as)) { as = s; aa = a; for (k = 1; k <= 6; k++) A[k] = M[k] } }
  printf "before (%.1f s): acc %+.3f %+.3f %+.3f norm %.3f", ba, B[4], B[5], B[6], sqrt(B[4]^2 + B[5]^2 + B[6]^2)
  if (as >= 0 && as < 0.006) { na = sqrt(A[4]^2+A[5]^2+A[6]^2); nb = sqrt(B[4]^2+B[5]^2+B[6]^2); c = (A[4]*B[4]+A[5]*B[5]+A[6]*B[6])/na/nb; printf " | after (%.1f s, gyro sd %.4f): acc %+.3f %+.3f %+.3f norm %.3f | angle between them %.1f deg, norm change %+.3f", aa, as, A[4], A[5], A[6], na, atan2(sqrt(1-c*c), c)*57.2958, na-nb }
  else printf " | no second after the landing"
  print "" }
