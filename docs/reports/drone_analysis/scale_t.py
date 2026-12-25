"""scale_t.py <mocap csv> <ground below first pose m> <est txt>... : per 30 s, height above ground, speed, and for
each estimate the ratio estimated / true of the distances covered in 5 s steps."""
import sys
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
g = np.loadtxt(sys.argv[1], delimiter=',', comments='#'); gt = g[:, 0] * 1e-9; gp = g[:, 1:4]; h0 = float(sys.argv[2])
es = [np.loadtxt(f, usecols=range(4)) for f in sys.argv[3:]]
ts = np.arange(gt[0], gt[-1], 5.0)
def at(t, tt, pp): return np.array([np.interp(t, tt, pp[:, k]) for k in range(3)]).T
G = at(ts, gt, gp); dg = np.linalg.norm(np.diff(G, axis=0), axis=1)
D = [np.linalg.norm(np.diff(at(ts, e[:, 0], e[:, 1:4]), axis=0), axis=1) for e in es]
ok = (ts[:-1] >= max(e[0, 0] for e in es)) & (ts[1:] <= min(e[-1, 0] for e in es))
print('  t (s)   height  speed |' + ''.join(' %9s' % f.split('_')[-1][:-4] for f in sys.argv[3:]))
for a in np.arange(ts[0], ts[-1], 30.0):
    m = ok & (ts[:-1] >= a) & (ts[:-1] < a + 30) & (dg > 5.0)
    if m.sum() < 3: continue
    print('%7.0f  %6.1f  %5.2f |' % (a, G[:-1][m][:, 2].mean() + h0, dg[m].mean() / 5) + ''.join(' %9.4f' % (d[m].sum() / dg[m].sum()) for d in D))
