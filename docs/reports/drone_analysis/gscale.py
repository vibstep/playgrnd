# diagnostic: gyroscope matrix and bias against the ground truth's rotation rate: gyro = M w_gt + b (least squares)
import sys, os
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
d = sys.argv[1]
gt = np.loadtxt(d + '/groundtruth.txt'); imu = np.loadtxt(d + '/mav0/imu0/data.csv', delimiter=',')
ti = imu[:, 0] * 1e-9; gyr = imu[:, 1:4]
t, q = gt[:, 0], gt[:, 4:8]
def rot(q):
    x, y, z, w = q.T
    return np.stack([np.stack([1-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)], 1), np.stack([2*(x*y+z*w), 1-2*(x*x+z*z), 2*(y*z-x*w)], 1), np.stack([2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x*x+y*y)], 1)], 1)
R = rot(q)
for K in (50, 100, 250):                       # ground-truth rotation over K samples (0.1, 0.2, 0.5 s)
    i = np.arange(0, len(t) - K, 5)
    dR = np.einsum('nji,njk->nik', R[i], R[i + K])       # R_i^T R_{i+K}
    c = np.clip((np.trace(dR, axis1=1, axis2=2) - 1) / 2, -1, 1); th = np.arccos(c)
    v = np.stack([dR[:, 2, 1] - dR[:, 1, 2], dR[:, 0, 2] - dR[:, 2, 0], dR[:, 1, 0] - dR[:, 0, 1]], 1)
    f = np.where(th < 1e-6, 0.5, th / (2 * np.sin(np.maximum(th, 1e-9))))
    dt = (t[i + K] - t[i])
    wgt = v * f[:, None] / dt[:, None]                 # mean body rate over the interval (first order)
    cs = np.vstack([np.zeros(3), np.cumsum(gyr[:-1] * np.diff(ti)[:, None], 0)])
    gm = (np.stack([np.interp(t[i + K], ti, cs[:, k]) - np.interp(t[i], ti, cs[:, k]) for k in range(3)], 1)) / dt[:, None]
    A = np.column_stack([wgt, np.ones(len(i))])
    X, *_ = np.linalg.lstsq(A, gm, rcond=None)          # rows: 3 of M^T, then b
    M = X[:3].T; b = X[3]
    res = gm - A @ X; res0 = gm - wgt - (gm - wgt).mean(0)
    print('%s over %.1f s: M diag %.4f %.4f %.4f | off-diag (mrad) xy %+.1f xz %+.1f yx %+.1f yz %+.1f zx %+.1f zy %+.1f | b %+.4f %+.4f %+.4f | residual rms %.4f (bias only: %.4f) | rate rms %.2f rad/s' % (os.path.basename(d), K / 500.0, M[0, 0], M[1, 1], M[2, 2], 1e3 * M[0, 1], 1e3 * M[0, 2], 1e3 * M[1, 0], 1e3 * M[1, 2], 1e3 * M[2, 0], 1e3 * M[2, 1], *b, np.sqrt((res**2).mean()), np.sqrt((res0**2).mean()), np.sqrt((wgt**2).sum(1).mean())))
