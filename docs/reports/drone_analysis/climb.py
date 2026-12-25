"""climb.py <mocap csv> <ground below first pose m> <step s> <t_end s> <tag=est txt,states>... : per step from the
start: height above ground, vertical and horizontal speed (truth), and per run the ratio estimated / true of the
distance covered in the step, the vergence state (mrad) and the vergence that would give scale 1."""
import sys
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np, os
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import relrot
RF = relrot.factory(os.environ['TRACKS'])
g = np.loadtxt(sys.argv[1], delimiter=',', comments='#'); gt = g[:, 0] * 1e-9; gp = g[:, 1:4]; h0 = float(sys.argv[2])
step = float(sys.argv[3]); tend = float(sys.argv[4])
runs = []
for a in sys.argv[5:]:
    tag, r = a.split('='); e, s = r.split(',')
    runs.append((tag, np.loadtxt(e, usecols=range(4)), np.loadtxt(s)))
def at(t, tt, pp): return np.array([np.interp(t, tt, pp[:, k]) for k in range(pp.shape[1])]).T
t0 = gt[0]
ts = np.arange(t0, min(gt[-1], t0 + tend), step)
G = at(ts, gt, gp); dG = np.diff(G, axis=0); dg = np.linalg.norm(dG, axis=1)
print(' t-t0  height  vz    vh  |' + ''.join(' %8s: ratio  verg  for-1 |' % r[0] for r in runs))
for i in range(len(ts) - 1):
    z = 0.5 * (G[i, 2] + G[i + 1, 2]) + h0
    line = '%5.0f  %6.1f %5.2f %5.2f |' % (ts[i] - t0, z, dG[i, 2] / step, np.linalg.norm(dG[i, :2]) / step)
    for tag, e, s in runs:
        if ts[i] < e[0, 0] or ts[i + 1] > e[-1, 0]:
            line += ' %31s|' % ''; continue
        d = np.linalg.norm(np.diff(at(ts[i:i + 2], e[:, 0], e[:, 1:4]), axis=0))
        m = (s[:, 0] >= ts[i]) & (s[:, 0] < ts[i + 1])
        v = np.median(relrot.rel(RF, s[m, 1:4][::3], s[m, 7:10][::3])[:, 1]) if m.any() else float('nan')
        if dg[i] > 0.4 * step:
            r = d / dg[i]; line += ' %15.3f %6.2f %6.2f |' % (r, v, v - (r - 1) * 0.3003 / z * 1e3)
        else:
            line += ' %15s %6.2f %6s |' % ('-', v, '')
    print(line)
