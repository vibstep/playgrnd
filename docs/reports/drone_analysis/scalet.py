# local scale of an estimate against the ground truth over time: path-length ratio in windows, and the estimated biases
import sys, os
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
gt = np.loadtxt(sys.argv[1]); es = np.loadtxt(sys.argv[2]); W = float(sys.argv[3]) if len(sys.argv) > 3 else 4.0
tg, pg = gt[:, 0], gt[:, 1:4]; te, pe = es[:, 0], es[:, 1:4]
m = (te > tg[0]) & (te < tg[-1]); te, pe, es = te[m], pe[m], es[m]
g = np.stack([np.interp(te, tg, pg[:, i]) for i in range(3)], 1)
# chord over 0.5 s steps to keep noise out of the path length
def chords(p, t, dt=0.5):
    idx = [0]
    for i in range(len(t)):
        if t[i] - t[idx[-1]] >= dt: idx.append(i)
    idx = np.array(idx); return t[idx[:-1]], np.linalg.norm(np.diff(p[idx], axis=0), axis=1), np.diff(p[idx], axis=0)
tc, ce, de = chords(pe, te); _, cg, dg = chords(g, te)
print('overall path ratio est/gt %.4f (gt path %.1f m); vertical: est dz range %.2f gt %.2f' % (ce.sum() / cg.sum(), cg.sum(), np.ptp(pe[:, 2]), np.ptp(g[:, 2])))
for a in np.arange(tc[0], tc[-1], W):
    s = (tc >= a) & (tc < a + W)
    if cg[s].sum() < 2: continue
    i = np.searchsorted(te, a + W / 2)
    hz = np.linalg.norm(de[s][:, :2], axis=1).sum() / max(np.linalg.norm(dg[s][:, :2], axis=1).sum(), 1e-9)
    print('  t %5.1f..%5.1f gt path %5.1f m  est/gt %.4f (horizontal %.4f)  dz est %+.2f gt %+.2f | ba %+.3f %+.3f %+.3f bg %+.4f %+.4f %+.4f' % (a - tg[0], a + W - tg[0], cg[s].sum(), ce[s].sum() / cg[s].sum(), hz, de[s][:, 2].sum(), dg[s][:, 2].sum(), *es[min(i, len(es) - 1), 11:17]))
