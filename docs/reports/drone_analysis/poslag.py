# per window: the time shift of the estimated positions against the ground truth's that aligns them best (rigid fit in
# the window), and the scale of a similarity fit; a lag growing with time = clocks running at different rates
import sys, os
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
d, esf = sys.argv[1], sys.argv[2]; W = float(sys.argv[3]) if len(sys.argv) > 3 else 10.0
td = float(open(d + '/timeshift.txt').read())
gt = np.loadtxt(d + '/groundtruth.txt'); es = np.loadtxt(esf)
tg = gt[:, 0] + td; te = es[:, 0]; pe = es[:, 1:4]
def fit(X, Y, scale):
    mx, my = X.mean(0), Y.mean(0); A, B = X - mx, Y - my
    U, S, Vt = np.linalg.svd(B.T @ A / len(X)); D = np.diag([1, 1, np.sign(np.linalg.det(U) * np.linalg.det(Vt))])
    R = U @ D @ Vt; s = (S * np.diag(D)).sum() / A.var(0).sum() if scale else 1.0
    r = (s * (R @ A.T).T - B); return np.sqrt((r ** 2).sum(1).mean()), s, np.arctan2(R[1, 0], R[0, 0])
out = []; t0 = max(te[0], tg[0] + 0.3)
while t0 + W <= min(te[-1], tg[-1] - 0.3):
    m = (te >= t0) & (te < t0 + W); best = None
    for tau in np.arange(-0.08, 0.0801, 0.004):
        g = np.stack([np.interp(te[m] + tau, tg, gt[:, 1 + i]) for i in range(3)], 1)
        r, s, y = fit(pe[m], g, False)
        if best is None or r < best[0]: best = (r, tau)
    # refine around the best
    taus = best[1] + np.arange(-0.004, 0.0041, 0.001); rs = []
    for tau in taus:
        g = np.stack([np.interp(te[m] + tau, tg, gt[:, 1 + i]) for i in range(3)], 1); rs.append(fit(pe[m], g, False)[0])
    tau = taus[int(np.argmin(rs))]
    g = np.stack([np.interp(te[m] + tau, tg, gt[:, 1 + i]) for i in range(3)], 1)
    r, s, y = fit(pe[m], g, True); r0 = fit(pe[m], np.stack([np.interp(te[m], tg, gt[:, 1 + i]) for i in range(3)], 1), False)[0]
    out.append((t0 + W / 2 - te[0], tau, s, y, r, r0)); t0 += W / 2
o = np.array(out); o[:, 3] = np.unwrap(o[:, 3])
for x in o: print('  t %5.1f  best lag %+6.1f ms  scale %.4f  yaw %+6.2f deg  residual %.3f m (at lag 0, rigid: %.3f)' % (x[0], 1e3 * x[1], x[2], np.degrees(x[3] - o[0, 3]), x[4], x[5]))
if len(o) > 2: print('  lag slope %+.2f ms/s, yaw slope %+.2f mrad/s, mean scale %.4f' % (1e3 * np.polyfit(o[:, 0], o[:, 1], 1)[0], 1e3 * np.polyfit(o[:, 0], o[:, 3], 1)[0], o[:, 2].mean()))
