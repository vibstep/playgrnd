# the accelerometer's bias during the flight, from the ground truth: per window of W s the mean of
# (accelerometer - R_gt^T (acceleration of the ground-truth position + g e_z)) in the body frame; next to it the
# estimator's accelerometer bias at the window's centre (columns 12-14 of its trajectory). Also the same for the gyro:
# mean of (gyro - body rate of the ground truth's attitude).
import sys, os
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
d = sys.argv[1]; esf = sys.argv[2] if len(sys.argv) > 2 and sys.argv[2] != '-' else None; W = float(sys.argv[3]) if len(sys.argv) > 3 else 6.0
G = 9.807; fs = 200.0
td = float(open(d + '/timeshift.txt').read())
gt = np.loadtxt(d + '/groundtruth.txt'); imu = np.loadtxt(d + '/mav0/imu0/data.csv', delimiter=',')
ti = imu[:, 0] * 1e-9; gyr = imu[:, 1:4]; acc = imu[:, 4:7]
tg = gt[:, 0] + td
def lp(x, sig):
    n = int(4 * sig * fs); k = np.exp(-0.5 * (np.arange(-n, n + 1) / (sig * fs)) ** 2); k /= k.sum()
    return np.convolve(x, k, mode='same')
def rot(q):
    x, y, z, w = q.T
    return np.stack([np.stack([1-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)], 1), np.stack([2*(x*y+z*w), 1-2*(x*x+z*z), 2*(y*z-x*w)], 1), np.stack([2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x*x+y*y)], 1)], 1)
tu = np.arange(tg[0] + 0.5, tg[-1] - 0.5, 1 / fs); sig = 0.04
p = np.stack([lp(np.interp(tu, tg, gt[:, 1 + i]), sig) for i in range(3)], 1)
a = np.gradient(np.gradient(p, 1 / fs, axis=0), 1 / fs, axis=0); a[:, 2] += G
q = gt[:, 4:8].copy()
for i in range(1, len(q)):
    if (q[i] * q[i - 1]).sum() < 0: q[i] = -q[i]
qu = np.stack([np.interp(tu, tg, q[:, i]) for i in range(4)], 1); qu /= np.linalg.norm(qu, axis=1)[:, None]
R = rot(qu)
fb = np.einsum('nji,nj->ni', R, a)                                   # specific force in the body frame, from the ground truth
am = np.stack([lp(np.interp(tu, ti, acc[:, i]), sig) for i in range(3)], 1)   # the accelerometer, same low-pass
# body rate of the ground truth: R^T dR/dt
dR = np.gradient(R, 1 / fs, axis=0); Om = np.einsum('nji,njk->nik', R, dR)
wg = np.stack([Om[:, 2, 1], Om[:, 0, 2], Om[:, 1, 0]], 1); wg = np.stack([lp(wg[:, i], sig) for i in range(3)], 1)
gm = np.stack([lp(np.interp(tu, ti, gyr[:, i]), sig) for i in range(3)], 1)
es = np.loadtxt(esf) if esf else None
m0 = int(1.0 * fs)
print('%s: window %.0f s; accelerometer - ground truth (m/s2) x y z | estimator ba | gyro - ground truth (mrad/s) x y z | estimator bg | mean |f| (m/s2), speed (m/s)' % (os.path.basename(d.rstrip('/')), W))
t0 = tu[m0]
while t0 + W <= tu[-m0]:
    m = (tu >= t0) & (tu < t0 + W); tc = t0 + W / 2
    r = (am[m] - fb[m]).mean(0); rg = 1e3 * (gm[m] - wg[m]).mean(0)
    v = np.linalg.norm(np.gradient(p[m], 1 / fs, axis=0), axis=1).mean()
    s = ''; sg = ''
    if es is not None:
        k = (es[:, 0] >= t0) & (es[:, 0] < t0 + W)
        if k.any(): s = ' | %+.3f %+.3f %+.3f' % tuple(es[k, 11:14].mean(0)); sg = ' | %+.2f %+.2f %+.2f' % tuple(1e3 * es[k, 14:17].mean(0))
        else: sg = ''
    print('  t %6.1f  %+.3f %+.3f %+.3f%s | %+.2f %+.2f %+.2f%s | %.2f %.1f' % (tc - ti[0], r[0], r[1], r[2], s, rg[0], rg[1], rg[2], sg, np.linalg.norm(fb[m], axis=1).mean(), v))
    t0 += W / 2
