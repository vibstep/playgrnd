#!/usr/bin/env python3
"""Reference of how the estimator's converter cuts the IMU stream into the segments of a frame, for the tests of
srif-models (tests/imu.rs). The loop below is the one of real/klt_frontend.py ("trapezoid segments of the raw IMU
stream clipped to [tprev, t]"), copied verbatim, run on a synthetic stream.

Output (repr precision):
  M t wx wy wz ax ay az        a sample (columns as imu0/data.csv, time in seconds)
  F tprev t                    a frame interval, followed by its segments
  G dt wx wy wz ax ay az       a segment, as written into the tracks file
"""
import numpy as np

rng = np.random.default_rng(20261123)
n = 700
ti = 1389.318243382 + np.cumsum(1e-3 * (1 + 0.05 * (2 * rng.random(n) - 1)))
tt = ti - ti[0]
imu = np.zeros((n, 7))
imu[:, 0] = ti
for k in range(3):
    imu[:, 1 + k] = rng.normal() * np.sin(9 * tt + k) + 0.5 * rng.normal() * np.cos(31 * tt) + 2e-3 * rng.normal(size=n)
    imu[:, 4 + k] = (-9.7, -0.5, 1.4)[k] + 3 * rng.normal() * np.sin(13 * tt + 2 * k) + 2e-2 * rng.normal(size=n)
for row in imu:
    print('M', ' '.join(repr(float(v)) for v in row))

# frame times: about 20 Hz, unrelated to the sample times; one frame time is put exactly on a sample
frames = list(ti[5] + 0.0123 + 0.05 * np.arange(12) + 1e-4 * rng.random(12))
frames[6] = ti[int(np.searchsorted(ti, frames[6]))]
tprev = None
for t in frames:
    if tprev is None:
        pk = []
    else:  # trapezoid segments of the raw IMU stream clipped to [tprev, t]
        j0 = np.searchsorted(ti, tprev, 'right') - 1; j1 = np.searchsorted(ti, t, 'left')
        pk = []
        for j in range(j0, j1):
            ta, tb = max(ti[j], tprev), min(ti[j + 1], t)
            if tb - ta > 1e-9:
                wa = (.5 * (ta + tb) - ti[j]) / (ti[j + 1] - ti[j]); s = (1 - wa) * imu[j, 1:7] + wa * imu[j + 1, 1:7]
                pk.append((tb - ta, *s))
        print('F', repr(float(tprev)), repr(float(t)))
        for seg in pk:
            print('G', ' '.join(repr(float(v)) for v in seg))
    tprev = t
