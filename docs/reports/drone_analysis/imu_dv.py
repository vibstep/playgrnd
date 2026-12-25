"""imu_dv.py <imu csv> <mocap csv> <rest0> <rest1> <a0> <a1> : vertical velocity change between a0 and a1 from the
accelerometer alone (|a| minus its mean over the rest interval [rest0, rest1]) against the ground truth."""
import sys
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
u = np.loadtxt(sys.argv[1], delimiter=',', comments='#'); t = u[:, 0] * 1e-9; a = u[:, 4:7]; w = u[:, 1:4]
g = np.loadtxt(sys.argv[2], delimiter=',', comments='#'); gt = g[:, 0] * 1e-9; gz = g[:, 3]
r0, r1, a0, a1 = [float(x) for x in sys.argv[3:7]]
print('imu rate %.1f Hz' % (1 / np.median(np.diff(t))))
m = (t >= r0) & (t <= r1); am = a[m].mean(axis=0); g0 = np.linalg.norm(am); up = am / g0
print('rest: |mean a| %.4f, mean |a| %.4f, sd per sample %.3f %.3f %.3f, gyro mean (mrad/s) %s' % (g0, np.linalg.norm(a[m], axis=1).mean(), *a[m].std(axis=0), np.round(w[m].mean(axis=0) * 1e3, 2)))
def vz(tc, h=0.5):
    k = (gt >= tc - h) & (gt <= tc + h); return np.polyfit(gt[k] - tc, gz[k], 1)[0]
# attitude change from the gyro, integrated from the rest interval, to keep 'up' in the body frame
def integrate(ta, tb):
    k = np.where((t >= r1) & (t <= tb))[0]; R = np.eye(3); upb = up.copy(); dv = 0.0; dvn = 0.0
    for i in k[:-1]:
        dt = t[i + 1] - t[i]
        if t[i] >= ta:
            dv += (a[i] @ upb - g0) * dt; dvn += (np.linalg.norm(a[i]) - g0) * dt
        th = (w[i] - w[m].mean(axis=0)) * dt; K = np.array([[0, -th[2], th[1]], [th[2], 0, -th[0]], [-th[1], th[0], 0]])
        upb = upb - K @ upb; upb /= np.linalg.norm(upb)
    return dv, dvn
dv, dvn = integrate(a0, a1); tv = vz(a1) - vz(a0)
print('%.1f -> %.1f s: dv from a.up %.3f, from |a| %.3f, truth %.3f m/s: ratio %.3f (%.3f)' % (a0, a1, dv, dvn, tv, dv / tv, dvn / tv))
