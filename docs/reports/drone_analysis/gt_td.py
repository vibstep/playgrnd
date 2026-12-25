# time offset between the ground truth's clock and the IMU's: body rates from the GT orientation against the gyroscope
import sys, os
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
d = sys.argv[1]
gt = np.loadtxt(d + '/groundtruth.txt'); imu = np.loadtxt(d + '/mav0/imu0/data.csv', delimiter=',')
ti = imu[:, 0] * 1e-9; w = imu[:, 1:4]
def qmul(a, b):  # x y z w
    ax, ay, az, aw = a.T; bx, by, bz, bw = b.T
    return np.stack([aw*bx + ax*bw + ay*bz - az*by, aw*by - ax*bz + ay*bw + az*bx, aw*bz + ax*by - ay*bx + az*bw, aw*bw - ax*bx - ay*by - az*bz], 1)
q = gt[:, 4:8]; t = gt[:, 0]
k = 10  # 20 ms baseline
qc = q[:-k].copy(); qc[:, :3] *= -1
dq = qmul(qc, q[k:])  # q_i^-1 q_{i+k}: body-frame increment
dq[dq[:, 3] < 0] *= -1
ang = 2 * np.arctan2(np.linalg.norm(dq[:, :3], axis=1), dq[:, 3])
axis = dq[:, :3] / np.maximum(np.linalg.norm(dq[:, :3], axis=1), 1e-12)[:, None]
wg = axis * (ang / (t[k:] - t[:-k]))[:, None]; tg = 0.5 * (t[k:] + t[:-k])
# smooth the gyro over the same 20 ms
ker = np.ones(k) / k
ws = np.stack([np.convolve(w[:, i], ker, 'same') for i in range(3)], 1)
best = None
for tau in np.arange(-0.15, 0.1501, 0.002):
    wi = np.stack([np.interp(tg + tau, ti, ws[:, i]) for i in range(3)], 1)
    b = np.median(wi - wg, axis=0)
    e = np.sqrt(np.mean(np.sum((wi - wg - b)**2, 1)))
    if best is None or e < best[0]: best = (e, tau, b)
    if abs(tau) < 1e-9: e0 = e
print('%s: gyro(t_gt + tau) fits the GT body rate best at tau = %+.3f s (rms %.4f rad/s; at tau 0: %.4f), gyro bias %s' % (os.path.basename(d), best[1], best[0], e0, np.round(best[2], 4)))
# also the norm only (independent of the body frame)
bn = None
for tau in np.arange(-0.15, 0.1501, 0.002):
    wn = np.interp(tg + tau, ti, np.linalg.norm(ws, axis=1))
    e = np.sqrt(np.mean((wn - np.linalg.norm(wg, axis=1))**2))
    if bn is None or e < bn[0]: bn = (e, tau)
print('   norm only: tau = %+.3f s (rms %.4f)' % (bn[1], bn[0]))
