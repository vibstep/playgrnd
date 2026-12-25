# the gyroscope alone against the ground truth's attitude: integrate (gyro - bias) over the ground truth's span, the
# bias taken from the seconds at rest before the take-off and (when there is one) after the landing, linear in time
# between them; the yaw of the result against the ground truth's yaw -> scale error of the rotation about the vertical
# args: <seq dir> <t rest before> <bx by bz> [<t rest after> <bx by bz>]   (times: seconds after the first IMU sample)
import sys, os
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
d = sys.argv[1]; a = [float(x) for x in sys.argv[2:]]
td = float(open(d + '/timeshift.txt').read())
gt = np.loadtxt(d + '/groundtruth.txt'); imu = np.loadtxt(d + '/mav0/imu0/data.csv', delimiter=',')
ti = imu[:, 0] * 1e-9; gyr = imu[:, 1:4]
tb, bb = ti[0] + a[0], np.array(a[1:4])
if len(a) >= 8: ta, ba = ti[0] + a[4], np.array(a[5:8])
else: ta, ba = tb + 1, bb
def rot(q):
    x, y, z, w = q
    return np.array([[1-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)], [2*(x*y+z*w), 1-2*(x*x+z*z), 2*(y*z-x*w)], [2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x*x+y*y)]])
def expm(v):
    th = np.linalg.norm(v); K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    if th < 1e-9: return np.eye(3) + K
    return np.eye(3) + np.sin(th) / th * K + (1 - np.cos(th)) / th**2 * K @ K
tg = gt[:, 0] + td
j0 = np.searchsorted(ti, tg[0]); j1 = np.searchsorted(ti, tg[-1]) - 1
R = rot(gt[np.searchsorted(tg, ti[j0]), 4:8]); out = []
for k in range(j0, j1):
    f = np.clip((ti[k] - tb) / (ta - tb), 0, 1) if len(a) >= 8 else 0.0
    R = R @ expm((gyr[k] - (bb + f * (ba - bb))) * (ti[k + 1] - ti[k]))
    if (k - j0) % 50 == 49:
        Rg = rot(gt[min(np.searchsorted(tg, ti[k + 1]), len(tg) - 1), 4:8])
        E = Rg @ R.T                                   # gyro's world -> ground truth's world
        out.append((ti[k + 1], np.arctan2(E[1, 0], E[0, 0]), np.arctan2(Rg[1, 0], Rg[0, 0]), np.degrees(np.arccos(np.clip(E[2, 2], -1, 1)))))
o = np.array(out); o[:, 1] = np.unwrap(o[:, 1]); o[:, 2] = np.unwrap(o[:, 2])
dpsi = o[:, 1] - o[0, 1]; psi = o[:, 2] - o[0, 2]; T = o[-1, 0] - o[0, 0]
eps = (dpsi * psi).sum() / (psi * psi).sum() if abs(psi[-1]) > 3 else float('nan')
print('%-18s %4.0f s, yaw turned %+7.1f rad (%+.2f rad/s): gyro yaw - true yaw at the end %+.3f rad = %+.2f mrad/s | as a scale error of the vertical rate: %+.2f %% | tilt of the gyro attitude at the end %.1f deg | bias %s'
      % (os.path.basename(d.rstrip('/')), T, psi[-1], psi[-1] / T, -dpsi[-1], -1e3 * dpsi[-1] / T, -100 * eps, o[-1, 3], 'before and after' if len(a) >= 8 else 'before only'))
