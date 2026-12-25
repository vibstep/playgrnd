# mean accelerometer vector and norm over the quietest 1 s windows before the take-off (first 40 s)
BEGIN { FS = "," } /^#/ { next }
{ n++; t = $1 * 1e-9; if (n == 1) t0 = t; if (t - t0 > 40) exit
  w = int((t - t0)); c[w]++; sx[w] += $5; sy[w] += $6; sz[w] += $7; q[w] += $5*$5 + $6*$6 + $7*$7; nn[w] += sqrt($5*$5 + $6*$6 + $7*$7); gg[w] += $2*$2+$3*$3+$4*$4 }
END { best = -1; for (w in c) { if (c[w] < 400) continue; mx = sx[w]/c[w]; my = sy[w]/c[w]; mz = sz[w]/c[w]; v = q[w]/c[w] - mx*mx - my*my - mz*mz; if (best < 0 || v < bv) { best = w; bv = v } }
  w = best; printf "rest second %d: acc mean %+.3f %+.3f %+.3f norm %.4f (sd %.3f)\n", w, sx[w]/c[w], sy[w]/c[w], sz[w]/c[w], sqrt((sx[w]/c[w])^2 + (sy[w]/c[w])^2 + (sz[w]/c[w])^2), sqrt(bv) }
