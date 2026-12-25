# stereo self-calibration prototype: a small rotation of camera 1 from the epipolar residuals of cross-camera matches
import sys, os, re
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
seq = sys.argv[1]; d = seq if os.path.isdir(seq) else os.path.join(os.environ.get('SRIF_DATA', os.path.expanduser('~/data')), 'uzhfpv', seq)
txt = open(d + '/dso/camchain.yaml').read()
def T(sec):
    rows = re.findall(r'-\s*\[([^\]]*)\]', sec)[:4]
    return np.array([[float(x) for x in r.split(',')] for r in rows])
c0, c1 = txt.split('cam1:')
Tc0 = T(c0.split('T_cam_imu:')[1]); Tc1 = T(c1.split('T_cam_imu:')[1].split('T_cn_cnm1')[0])
T10 = Tc1 @ np.linalg.inv(Tc0); R10, t10 = T10[:3, :3], T10[:3, 3]
sk = lambda v: np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
E = sk(t10) @ R10
m = np.loadtxt(sys.argv[2])
fu = 277.0
def unit(a): return a / np.linalg.norm(a, axis=1)[:, None]
b0 = unit(np.column_stack([m[:, 6], m[:, 7], np.ones(len(m))])); b1 = unit(np.column_stack([m[:, 8], m[:, 9], np.ones(len(m))]))
n = unit(b0 @ E.T)
def fit(sel, it=10):
    dl = np.zeros(3)
    for _ in range(it):
        r = np.sum(n[sel] * b1[sel], 1) + np.cross(b1[sel], n[sel]) @ dl
        w = 1.0 / np.maximum(1.0, np.abs(r) * fu / 1.0)  # Huber at 1 px
        J = np.cross(b1[sel], n[sel])
        A = (J * w[:, None]).T @ J + np.eye(3) * (1.0 / 0.03**2) * 1e-4
        dl = np.linalg.solve(A, -(J * w[:, None]).T @ np.sum(n[sel] * b1[sel], 1))
    r = (np.sum(n[sel] * b1[sel], 1) + np.cross(b1[sel], n[sel]) @ dl) * fu
    r0 = np.sum(n[sel] * b1[sel], 1) * fu
    return dl, r0, r
k = m[:, 0]
segs = [('all', np.ones(len(m), bool))] + [('frames %d-%d' % (a, b), (k >= a) & (k < b)) for a, b in zip(np.linspace(0, k.max() + 1, 7)[:-1].astype(int), np.linspace(0, k.max() + 1, 7)[1:].astype(int))]
for name, sel in segs:
    if sel.sum() < 200: continue
    dl, r0, r = fit(sel)
    print('%s %-18s n %6d  delta (mrad) %6.2f %6.2f %6.2f | residual px before: median %5.2f |.|<1.5 %3.0f%%  after: quartiles %5.2f %5.2f %5.2f |.|<1.5 %3.0f%%' % (seq, name, sel.sum(), *(1e3 * dl), np.median(r0), 100 * np.mean(np.abs(r0) < 1.5), *np.percentile(r, [25, 50, 75]), 100 * np.mean(np.abs(r) < 1.5)))
