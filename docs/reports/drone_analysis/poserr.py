# position error structure of an estimate against the ground truth: time shift scan, scale, along/cross/vertical parts
import sys, os
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
gt = np.loadtxt(sys.argv[1]); es = np.loadtxt(sys.argv[2])
tg, pg = gt[:, 0], gt[:, 1:4]; te, pe, ve = es[:, 0], es[:, 1:4], es[:, 8:11]
def align(X, Y, scale=False):
    mx, my = X.mean(0), Y.mean(0); A, B = X - mx, Y - my
    U, S, Vt = np.linalg.svd(B.T @ A / len(X)); D = np.diag([1, 1, np.sign(np.linalg.det(U) * np.linalg.det(Vt))])
    R = U @ D @ Vt; s = (S * np.diag(D)).sum() / A.var(0).sum() if scale else 1.0
    return R, my - s * R @ mx, s
def at(tau):
    m = (te + tau > tg[0]) & (te + tau < tg[-1])
    g = np.stack([np.interp(te[m] + tau, tg, pg[:, i]) for i in range(3)], 1)
    return m, g
res = []
for tau in np.arange(-0.2, 0.2001, 0.01):
    m, g = at(tau); R, t, s = align(pe[m], g); e = (pe[m] @ R.T + t) - g
    res.append((np.sqrt((e**2).sum(1).mean()), tau))
print('ATE (se3) by time shift tau [GT taken at t_est + tau]: ' + ' '.join('%+.2f:%.3f' % (b, a) for a, b in res[::4]))
print('best tau %+.2f s -> ATE %.3f m (tau 0: %.3f m)' % (min(res)[1], min(res)[0], res[len(res)//2][0]))
m, g = at(0.0); R, t, s = align(pe[m], g, True); print('sim3 scale %.4f' % s)
R, t, _ = align(pe[m], g); e = (pe[m] @ R.T + t) - g
# GT velocity direction
vg = np.gradient(g, te[m], axis=0); sp = np.linalg.norm(vg, axis=1); u = vg / np.maximum(sp, 1e-6)[:, None]
along = (e * u).sum(1); vert = e[:, 2]; cross = np.linalg.norm(e - along[:, None] * u - np.outer(vert, [0, 0, 1]) * (1 - u[:, 2:3]**2), axis=1)
print('error rms: total %.3f along-track %.3f vertical %.3f | corr(along, speed) %.2f; fit along = a*speed: a = %.4f s (a time lag)' % (np.sqrt((e**2).sum(1).mean()), np.sqrt((along**2).mean()), np.sqrt((vert**2).mean()), np.corrcoef(along, sp)[0, 1], (along * sp).sum() / (sp * sp).sum()))
# estimated speed vs GT speed
ves = np.linalg.norm(ve[m], axis=1)
print('speed: est/gt ratio median %.4f (moving > 2 m/s: n %d)' % (np.median(ves[sp > 2] / sp[sp > 2]), (sp > 2).sum()))
k = m.sum()
for i in range(0, k, max(1, k // 14)):
    print('  t %5.1f speed gt %5.2f est %5.2f | err xyz %6.2f %6.2f %6.2f | along %6.2f' % (te[m][i] - tg[0], sp[i], ves[i], *e[i], along[i]))
