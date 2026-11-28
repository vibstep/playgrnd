#!/usr/bin/env python3
"""nt_noise.py <dir> <i0> <i1> : noise of the SLAM images (8 bit) from frames i0..i1 of <dir>/{left,right}_<i>.png taken
while the head is still (sequence_4_2: 0.4-2.5 s, exposure 14 ms, gain 15).
  temporal noise   consecutive frames: var(I2 - I1) / 2 on pixels whose local gradient is small (|grad| < GMAX DN/px:
                   a residual head rotation of ~0.6 px per frame moves them little), by intensity bin (robust: MAD)
  fixed pattern    temporal mean over all frames minus its 3x3 median: pixels persistently above / below (hot / cold)
  speckles         per frame, I - median3x3(I) on flat pixels: the share beyond 4 and 6 sigma of the temporal noise at that
                   intensity against a Gaussian's (isolated outlier pixels)
The front end works on s = 16 sqrt(I) (photo/img.rs, PHGAMMA): sigma_s = 8 sigma_I / sqrt(I) is printed too."""
import sys

import numpy as np
from PIL import Image

D, i0, i1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
GMAX = 0.5


def med3(a):
    p = np.pad(a, 1, mode="edge")
    st = np.stack([p[y:y + a.shape[0], x:x + a.shape[1]] for y in range(3) for x in range(3)])
    return np.median(st, axis=0)


for cam in ("left", "right"):
    fr = [np.asarray(Image.open(f"{D}/{cam}_{i}.png")).astype(float) for i in range(i0, i1 + 1)]
    H, W = fr[0].shape
    yy, xx = np.mgrid[0:H, 0:W]
    circ = (xx - W / 2) ** 2 + (yy - H / 2) ** 2 < (0.45 * W) ** 2
    bins = [(0, 4), (4, 8), (8, 16), (16, 32), (32, 64), (64, 128), (128, 250)]
    acc = {b: [] for b in bins}
    for a, b in zip(fr[:-1], fr[1:]):
        m = 0.5 * (a + b)
        gy, gx = np.gradient(m)
        ok = circ & (np.hypot(gx, gy) < GMAX) & (a < 250) & (b < 250)
        d = (b - a)[ok]
        mm = m[ok]
        for lo, hi in bins:
            s = (mm >= lo) & (mm < hi)
            acc[(lo, hi)].append(d[s])
    print(f"== {cam}: {len(fr)} frames {i0}..{i1}")
    print("  intensity  n_pix   sigma_I(DN, MAD)  sigma_I(std)  sigma_s (sqrt units, 16 sqrt I)")
    sig = {}
    for (lo, hi), v in acc.items():
        v = np.concatenate(v) if v else np.array([])
        if len(v) < 500:
            continue
        s_mad = 1.4826 * np.median(np.abs(v - np.median(v))) / np.sqrt(2)
        s_std = np.std(v) / np.sqrt(2)
        Im = 0.5 * (lo + hi)
        sig[(lo, hi)] = s_mad
        print(f"  {lo:3d}-{hi:<3d} {len(v):8d} {s_mad:10.3f} {s_std:14.3f} {8 * s_mad / np.sqrt(max(Im, 1)):14.3f}")
    # fixed pattern
    M = np.mean(fr, axis=0)
    S = np.std(fr, axis=0)
    R = M - med3(M)
    gy, gx = np.gradient(M)
    flat = circ & (np.hypot(gx, gy) < 1.0)
    for thr in (3, 5, 10):
        hot = flat & (R > thr)
        cold = flat & (R < -thr)
        print(f"  fixed pattern: flat pixels {flat.sum()}, mean - median3x3 > {thr} DN: {hot.sum()} ({hot.mean() / max(flat.mean(), 1e-9):.2e} of flat), < -{thr}: {cold.sum()}")
    # speckles
    ex4 = ex6 = n = 0
    for a in fr:
        r = a - med3(a)
        gy, gx = np.gradient(med3(a))
        ok = circ & (np.hypot(gx, gy) < GMAX) & (a < 250)
        sl = np.full(a.shape, np.nan)
        for (lo, hi), s in sig.items():
            sl[(a >= lo) & (a < hi)] = s
        z = np.abs(r[ok]) / (1.1 * sl[ok])
        z = z[np.isfinite(z)]
        n += len(z)
        ex4 += (z > 4).sum()
        ex6 += (z > 6).sum()
    print(f"  speckles (|I - median3x3| / 1.1 sigma(I), flat pixels, {n} samples): > 4: {ex4 / n:.2e} (Gaussian 6.3e-5), > 6: {ex6 / n:.2e} (Gaussian 2.0e-9)")
