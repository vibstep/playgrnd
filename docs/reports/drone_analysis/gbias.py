# diagnostic: the gyroscope bias implied by the ground truth's rotation, in windows, next to the estimator's
import sys, os
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
tau = float(os.environ.get("TAU", "0")); d = sys.argv[1]; W = float(sys.argv[3]) if len(sys.argv) > 3 else 4.0
gt = np.loadtxt(d + '/groundtruth.txt'); imu = np.loadtxt(d + '/mav0/imu0/data.csv', delimiter=',')
es = np.loadtxt(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2] != '-' else None
ti = imu[:, 0] * 1e-9; gyr = imu[:, 1:4]
t, q = gt[:, 0], gt[:, 4:8]
def rot(q):
    x, y, z, w = q.T
    return np.stack([np.stack([1-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)], 1), np.stack([2*(x*y+z*w), 1-2*(x*x+z*z), 2*(y*z-x*w)], 1), np.stack([2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x*x+y*y)], 1)], 1)
R = rot(q)
def log(Rm):
    c = np.clip((np.trace(Rm) - 1) / 2, -1, 1); th = np.arccos(c)
    v = np.array([Rm[2, 1] - Rm[1, 2], Rm[0, 2] - Rm[2, 0], Rm[1, 0] - Rm[0, 1]])
    return v * (0.5 if th < 1e-6 else th / (2 * np.sin(th)))
def expm(v):
    th = np.linalg.norm(v); K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    if th < 1e-9: return np.eye(3) + K
    return np.eye(3) + np.sin(th) / th * K + (1 - np.cos(th)) / th**2 * K @ K
# per window: integrate the gyroscope between the first and the last ground-truth stamp; the bias that closes the
# rotation (first order: the rotation error divided by the time, in the body frame at mid window)
for a in np.arange(t[0], t[-1] - W, W):
    i0 = np.searchsorted(t, a); i1 = np.searchsorted(t, a + W) - 1
    j0 = np.searchsorted(ti, t[i0] + tau); j1 = np.searchsorted(ti, t[i1] + tau)
    Rg = np.eye(3); acc = np.zeros(3); T = 0.0
    # bias sensitivity: d(log err)/d(b) ~ -sum_k R(k..end)^T dt; solve by two-pass Gauss-Newton on b
    b = np.zeros(3)
    for it in range(3):
        Rg = np.eye(3); J = np.zeros((3, 3))
        for k in range(j0, j1):
            dt = ti[k + 1] - ti[k]; dR = expm((gyr[k] - b) * dt)
            J = dR.T @ J - np.eye(3) * dt
            Rg = Rg @ dR
        e = log((R[i0].T @ R[i1]).T @ Rg)          # gyro rotation relative to the truth, at the end's body frame
        b = b - np.linalg.solve(J, e)
    line = 't %5.1f..%5.1f gyro bias from GT %+.4f %+.4f %+.4f' % (a - t[0], a + W - t[0], *b)
    if es is not None:
        m = (es[:, 0] >= a) & (es[:, 0] < a + W)
        if m.any(): line += ' | estimator %+.4f %+.4f %+.4f' % tuple(es[m][:, 14:17].mean(0))
    print(line)
