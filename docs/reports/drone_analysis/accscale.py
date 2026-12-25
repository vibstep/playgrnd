# diagnostic: the accelerometer against the specific force implied by the ground truth (per-axis scale and bias)
import sys, os
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
d = sys.argv[1]; G = float(sys.argv[2]) if len(sys.argv) > 2 else 9.807
gt = np.loadtxt(d + '/groundtruth.txt'); imu = np.loadtxt(d + '/mav0/imu0/data.csv', delimiter=',')
ti = imu[:, 0] * 1e-9; acc = imu[:, 4:7]; gyr = imu[:, 1:4]
t, p, q = gt[:, 0], gt[:, 1:4], gt[:, 4:8]
def rot(q):
    x, y, z, w = q.T
    return np.stack([np.stack([1-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)], 1), np.stack([2*(x*y+z*w), 1-2*(x*x+z*z), 2*(y*z-x*w)], 1), np.stack([2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x*x+y*y)], 1)], 1)
R = rot(q)
dt = np.median(np.diff(t))
# smooth with a Gaussian of sigma W seconds, differentiate twice
def smooth(x, sig):
    n = int(4 * sig / dt); k = np.exp(-0.5 * (np.arange(-n, n + 1) * dt / sig)**2); k /= k.sum()
    return np.stack([np.convolve(x[:, i], k, 'same') for i in range(x.shape[1])], 1)
for sig in (0.05, 0.1, 0.2):
    ps = smooth(p, sig)
    a_w = np.gradient(np.gradient(ps, t, axis=0), t, axis=0)
    f_w = a_w + np.array([0, 0, G])
    f_b = np.einsum('nji,nj->ni', R, f_w)          # R^T f_w
    # accelerometer smoothed the same way, at the GT stamps
    am = np.stack([np.interp(t + float(os.environ.get("TAU", "0")), ti, acc[:, i]) for i in range(3)], 1)
    ams = smooth(am, sig)
    n = int(6 * sig / dt); sl = slice(n, len(t) - n)
    out = []
    for i in range(3):
        A = np.column_stack([f_b[sl, i], np.ones(len(t[sl]))]); s, b = np.linalg.lstsq(A, ams[sl, i], rcond=None)[0]
        out.append('axis %d: scale %.4f bias %+.3f' % (i, s, b))
    # one common scale + bias vector
    A = np.zeros((3 * len(t[sl]), 4)); y = np.zeros(3 * len(t[sl]))
    for i in range(3):
        A[i::3, 0] = f_b[sl, i]; A[i::3, 1 + i] = 1; y[i::3] = ams[sl, i]
    c = np.linalg.lstsq(A, y, rcond=None)[0]
    res = y - A @ c
    print('%s smoothing %.2f s: %s | common scale %.4f bias %+.3f %+.3f %+.3f (residual rms %.3f m/s2); mean |f| meas %.3f gt %.3f' % (os.path.basename(d), sig, '; '.join(out), c[0], c[1], c[2], c[3], np.sqrt((res**2).mean()), np.linalg.norm(ams[sl], axis=1).mean(), np.linalg.norm(f_b[sl], axis=1).mean()))
