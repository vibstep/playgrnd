# yaw of the estimated path against the ground-truth positions (the total station's, independent of anybody's gyroscope):
# per window of W s the rotation that aligns the estimated positions with the true ones; its yaw over time, next to the
# yaw of the orientation error (estimated attitude against the ground truth's attitude) at the window's centre
import sys, os
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
d, esf = sys.argv[1], sys.argv[2]; W = float(sys.argv[3]) if len(sys.argv) > 3 else 10.0
td = float(open(d + '/timeshift.txt').read())
gt = np.loadtxt(d + '/groundtruth.txt'); es = np.loadtxt(esf)
def rot(q):
    x, y, z, w = q.T
    return np.stack([np.stack([1-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)], 1), np.stack([2*(x*y+z*w), 1-2*(x*x+z*z), 2*(y*z-x*w)], 1), np.stack([2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x*x+y*y)], 1)], 1)
tg = gt[:, 0] + td; te = es[:, 0]
m = (te > tg[0]) & (te < tg[-1]); es = es[m]; te = te[m]
pg = np.stack([np.interp(te, tg, gt[:, 1 + i]) for i in range(3)], 1); pe = es[:, 1:4]
ig = np.clip(np.searchsorted(tg, te), 0, len(tg) - 1)
Rg = rot(gt[ig, 4:8]); Re = rot(np.column_stack([es[:, 5:8], es[:, 4]]))
def align(X, Y):
    mx, my = X.mean(0), Y.mean(0); A, B = X - mx, Y - my
    U, S, Vt = np.linalg.svd(B.T @ A); D = np.diag([1, 1, np.sign(np.linalg.det(U) * np.linalg.det(Vt))])
    return U @ D @ Vt
def yaw(R): return np.arctan2(R[1, 0], R[0, 0])
# orientation error in the world frames: R_g R_e^T maps the estimate's world onto the ground truth's
out = []; t0 = te[0]
while t0 + W <= te[-1]:
    a = np.searchsorted(te, t0); b = np.searchsorted(te, t0 + W); c = (a + b) // 2
    Rp = align(pe[a:b], pg[a:b])                       # estimate's world -> ground truth's world, from positions
    Ro = Rg[c] @ Re[c].T                               # the same from the attitudes at the centre
    res = np.sqrt((((Rp @ (pe[a:b] - pe[a:b].mean(0)).T).T - (pg[a:b] - pg[a:b].mean(0))) ** 2).sum(1).mean())
    out.append((t0 + W / 2 - te[0], yaw(Rp), yaw(Ro), res)); t0 += W / 4
o = np.array(out); o[:, 1] = np.unwrap(o[:, 1]); o[:, 2] = np.unwrap(o[:, 2])
print('   t   yaw from positions (deg)  yaw from attitudes (deg)  position residual (m)   [both relative to the first window]')
for x in o: print('%5.1f   %+7.2f   %+7.2f   %.3f' % (x[0], np.degrees(x[1] - o[0, 1]), np.degrees(x[2] - o[0, 2]), x[3]))
p1 = np.polyfit(o[:, 0], o[:, 1], 1); p2 = np.polyfit(o[:, 0], o[:, 2], 1)
print('slopes: positions %+.2f mrad/s, attitudes %+.2f mrad/s' % (1e3 * p1[0], 1e3 * p2[0]))
