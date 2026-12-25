# tilt (gravity direction in the body frame) of an estimate against the ground truth, and the time shift that fits best
import sys, os
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
gt = np.loadtxt(sys.argv[1]); es = np.loadtxt(sys.argv[2])
def rot(q):  # x y z w -> R (n,3,3)
    x, y, z, w = q.T
    return np.stack([np.stack([1-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)], 1), np.stack([2*(x*y+z*w), 1-2*(x*x+z*z), 2*(y*z-x*w)], 1), np.stack([2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x*x+y*y)], 1)], 1)
Rg = rot(gt[:, 4:8]); Re = rot(np.column_stack([es[:, 5:8], es[:, 4]]))
gb_g = Rg[:, 2, :]  # R^T e_z = third row
gb_e = Re[:, 2, :]
te = es[:, 0]; tg = gt[:, 0]
m = (te > tg[0] + 0.3) & (te < tg[-1] - 0.3)
def tilt(tau):
    g = np.stack([np.interp(te[m] + tau, tg, gb_g[:, i]) for i in range(3)], 1)
    g /= np.linalg.norm(g, axis=1)[:, None]
    c = np.clip(np.sum(g * gb_e[m], 1), -1, 1)
    return np.degrees(np.arccos(c)), g
a0, g0 = tilt(0.0)
best = min(((np.sqrt(np.mean(tilt(tau)[0]**2)), tau) for tau in np.arange(-0.2, 0.2001, 0.005)))
print('tilt error at tau 0: mean %.3f deg, median %.3f, max %.3f | best time shift %+.3f s: rms %.3f deg (rms at 0: %.3f)' % (a0.mean(), np.median(a0), a0.max(), best[1], best[0], np.sqrt(np.mean(a0**2))))
# the mean difference of the gravity direction in the body frame (a constant rotation between the two body frames shows here)
d = gb_e[m] - g0
print('mean of g_body(est) - g_body(gt): %s (sd %s)' % (np.round(d.mean(0), 4), np.round(d.std(0), 4)))
# position: speed and yaw-aligned position error
k = len(a0)
for i in range(0, k, max(1, k // 12)):
    print('  t %.1f tilt %.2f deg  g_b est %s gt %s' % (te[m][i] - tg[0], a0[i], np.round(gb_e[m][i], 3), np.round(g0[i], 3)))
