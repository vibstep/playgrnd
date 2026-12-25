# the clock of the ground truth against the IMU's, without the ground truth's orientation: the squared norm of the
# accelerometer (rotation invariant) against the squared norm of the specific force that the ground-truth positions
# imply, both low-passed with the same zero-phase filter; tau = the lag at which accelerometer(t_gt + tau) fits best.
# Also the gyroscope's norm against the norm of the ground truth's rotation rate (its orientation's clock).
import sys, os
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
fs = 200.0
def lp(x, sig):
    n = int(4 * sig * fs); k = np.exp(-0.5 * (np.arange(-n, n + 1) / (sig * fs)) ** 2); k /= k.sum()
    return np.convolve(x, k, mode='same')
def lag(sig_gt, t_u, t_i, s_i, lo=-0.05, hi=0.05):
    taus = np.arange(lo, hi + 1e-9, 0.001); c = []
    a = sig_gt - sig_gt.mean()
    for tau in taus:
        b = np.interp(t_u + tau, t_i, s_i); b = b - b.mean()
        c.append((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum()))
    c = np.array(c); i = int(c.argmax())
    if 0 < i < len(c) - 1:
        d = c[i - 1] - 2 * c[i] + c[i + 1]; off = 0.5 * (c[i - 1] - c[i + 1]) / d if d != 0 else 0.0
    else:
        off = 0.0
    return taus[i] + off * 0.001, c[i]
for d in sys.argv[1:]:
    gt = np.loadtxt(d + '/groundtruth.txt'); imu = np.loadtxt(d + '/mav0/imu0/data.csv', delimiter=',')
    ti = imu[:, 0] * 1e-9; acc = imu[:, 4:7]; gyr = imu[:, 1:4]
    t, p, q = gt[:, 0], gt[:, 1:4], gt[:, 4:8]
    tu = np.arange(t[0] + 1.5, t[-1] - 1.5, 1 / fs)
    out = []
    for sig in (0.06, 0.10, 0.16):
        ps = np.stack([lp(np.interp(tu, t, p[:, i]), sig) for i in range(3)], 1)
        a = np.gradient(np.gradient(ps, 1 / fs, axis=0), 1 / fs, axis=0)
        f2 = ((a + np.array([0, 0, 9.807])) ** 2).sum(1)
        # the accelerometer: squared norm on its own clock, the same low-pass twice over (position was smoothed once
        # before two derivatives; the squared norm of the smoothed signal is compared with the smoothed squared norm)
        tiu = np.arange(ti[0], ti[-1], 1 / fs)
        a2 = lp(np.interp(tiu, ti, (acc ** 2).sum(1)), sig)
        m = slice(int(1.0 * fs), -int(1.0 * fs))
        tau, c = lag(lp(f2, sig)[m], tu[m], tiu, lp(a2, sig))
        out.append('%+.1f ms (r %.2f)' % (tau * 1e3, c))
    # rotation rate norm from the ground truth's orientation
    k = 5
    qa, qb = q[:-2 * k], q[2 * k:]
    dq = np.abs((qa * qb).sum(1)).clip(0, 1); w = 2 * np.arccos(dq) / (t[2 * k:] - t[:-2 * k]); tw = t[k:-k]
    wu = lp(np.interp(tu, tw, w), 0.03)
    gi = lp(np.interp(tiu, ti, np.linalg.norm(gyr, axis=1)), 0.03)
    m = slice(int(1.0 * fs), -int(1.0 * fs))
    tg, cg = lag(wu[m], tu[m], tiu, gi)
    sh = open(d + '/timeshift.txt').read().strip() if os.path.exists(d + '/timeshift.txt') else '?'
    print('%-20s position clock: %s | orientation clock: %+.1f ms (r %.2f) | camera shift %.1f ms | mean speed %.1f m/s, rate %.2f rad/s'
          % (os.path.basename(d.rstrip('/')), ', '.join(out), tg * 1e3, cg, float(sh) * 1e3,
             np.linalg.norm(np.gradient(ps, 1 / fs, axis=0), axis=1).mean(), wu.mean()))
