# how the estimated rotation departs from the ground truth's: over windows of W s, the rotation error accumulated in
# the window (body frame, rad/s) next to the mean rotation rate of the window; then a fit err_rate = A w + b
import sys, os
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
d, esf = sys.argv[1], sys.argv[2]; W = float(sys.argv[3]) if len(sys.argv) > 3 else 2.0
td = float(open(d + '/timeshift.txt').read())
gt = np.loadtxt(d + '/groundtruth.txt'); es = np.loadtxt(esf)
def rot(q):  # x y z w
    x, y, z, w = q.T
    return np.stack([np.stack([1-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)], 1), np.stack([2*(x*y+z*w), 1-2*(x*x+z*z), 2*(y*z-x*w)], 1), np.stack([2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x*x+y*y)], 1)], 1)
def log(Rm):
    c = np.clip((np.trace(Rm) - 1) / 2, -1, 1); th = np.arccos(c)
    v = np.array([Rm[2, 1] - Rm[1, 2], Rm[0, 2] - Rm[2, 0], Rm[1, 0] - Rm[0, 1]])
    return v * (0.5 if th < 1e-6 else th / (2 * np.sin(th)))
tg = gt[:, 0] + td; Rg = rot(gt[:, 4:8])               # ground truth on the IMU's clock
te = es[:, 0]; Re = rot(np.column_stack([es[:, 5:8], es[:, 4]]))
m = (te > tg[0]) & (te < tg[-1]); te, Re, es = te[m], Re[m], es[m]
ig = np.clip(np.searchsorted(tg, te), 0, len(tg) - 1)   # nearest later GT sample (500 Hz)
rows = []
t0 = te[0]
while t0 + W < te[-1]:
    a = np.searchsorted(te, t0); b = np.searchsorted(te, t0 + W)
    dRg = Rg[ig[a]].T @ Rg[ig[b]]; dRe = Re[a].T @ Re[b]
    e = log(dRg.T @ dRe) / (te[b] - te[a])               # error rate, body frame at the window's end
    w = log(dRg) / (te[b] - te[a])                       # mean rate (rotation vector of the window / time)
    # world-vertical component of the error: yaw rate error
    ez = (Rg[ig[b]] @ e)[2]
    rows.append((t0 - te[0], *e, *w, ez, np.linalg.norm(es[a:b, 8:11], axis=1).mean()))
    t0 += W
r = np.array(rows)
print('  t    err rate x y z (mrad/s) | mean rate x y z (rad/s) | yaw err rate (mrad/s) | speed')
for x in r[:: max(1, len(r) // 14)]:
    print('%5.1f  %+6.2f %+6.2f %+6.2f | %+5.2f %+5.2f %+5.2f | %+6.2f | %4.1f' % (x[0], *(1e3 * x[1:4]), *x[4:7], 1e3 * x[7], x[8]))
E = r[:, 1:4]; Wm = r[:, 4:7]
A = np.column_stack([Wm, np.ones(len(r))]); X, *_ = np.linalg.lstsq(A, E, rcond=None)
print('mean err rate (mrad/s): %+.2f %+.2f %+.2f | yaw %+.2f | mean rate %+.2f %+.2f %+.2f rad/s' % (*(1e3 * E.mean(0)), 1e3 * r[:, 7].mean(), *Wm.mean(0)))
print('fit err = A w + b: A (1e-3) rows', np.round(1e3 * X[:3].T, 2).tolist(), 'b (mrad/s)', np.round(1e3 * X[3], 2).tolist(), '| residual rms (mrad/s) %.2f of %.2f' % (1e3 * np.sqrt(((E - A @ X) ** 2).mean()), 1e3 * np.sqrt((E ** 2).mean())))
