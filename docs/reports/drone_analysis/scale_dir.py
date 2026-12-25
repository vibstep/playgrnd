"""scale_dir.py <mocap csv> <est txt> <t0> <t1>: ratio estimated / true of 5 s distances by direction of flight in the body frame"""
import sys
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
g = np.loadtxt(sys.argv[1], delimiter=',', comments='#'); gt = g[:, 0] * 1e-9; gp = g[:, 1:4]
e = np.loadtxt(sys.argv[2], usecols=range(8)); a, b = float(sys.argv[3]), float(sys.argv[4])
def Rq(q):
    w, x, y, z = q / np.linalg.norm(q)
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)], [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)], [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])
at = lambda t, tt, pp: np.array([np.interp(t, tt, pp[:, k]) for k in range(3)]).T
rows = []
for off in (0.0, 2.5):
    ts = np.arange(max(a, gt[0], e[0, 0]) + off, min(b, gt[-1], e[-1, 0]), 5.0)
    G = np.diff(at(ts, gt, gp), axis=0); Ee = np.diff(at(ts, e[:, 0], e[:, 1:4]), axis=0)
    for k in range(len(G)):
        i = np.searchsorted(e[:, 0], ts[k] + 2.5); vb = Rq(e[i, 4:8]).T @ Ee[k] / 5
        rows.append((np.linalg.norm(Ee[k]), np.linalg.norm(G[k]), vb[0], vb[1], vb[2]))
r = np.array(rows); m = r[:, 1] > 12
print('%d chords of 5 s faster than 2.4 m/s; all: %.4f' % (m.sum(), r[m, 0].sum() / r[m, 1].sum()))
for name, s in (('along +y of the body (the baseline)', (r[:, 3] > 2.5)), ('along -y', (r[:, 3] < -2.5)), ('along +x', (r[:, 2] > 2.5)), ('along -x', (r[:, 2] < -2.5))):
    s = s & m
    if s.sum() > 2: print('  %-36s: %3d chords, ratio %.4f (sd of single chords %.4f)' % (name, s.sum(), r[s, 0].sum() / r[s, 1].sum(), np.std(r[s, 0] / r[s, 1])))
