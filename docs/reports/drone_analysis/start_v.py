"""start_v.py <mocap csv> <ground m> <t_end s> <tag=est txt,states>... : per second from the start of the estimate:
true height, true vertical speed and speed, and per run estimated speed / true speed (from the velocity columns),
vergence state (mrad), accelerometer bias z."""
import sys
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
g = np.loadtxt(sys.argv[1], delimiter=',', comments='#'); gt = g[:, 0] * 1e-9; gp = g[:, 1:4]; h0 = float(sys.argv[2]); tend = float(sys.argv[3])
runs = []
for a in sys.argv[4:]:
    tag, r = a.split('='); e, s = r.split(',')
    runs.append((tag, np.loadtxt(e, usecols=range(11)), np.loadtxt(s)))
# true velocity: slope of a line through 1 s of positions
def gv(t):
    m = (gt >= t - 0.5) & (gt <= t + 0.5)
    return np.array([np.polyfit(gt[m] - t, gp[m, k], 1)[0] for k in range(3)])
t0 = max(r[1][0, 0] for r in runs)
print('    t  height   vz   |v| |' + ''.join(' %8s: |v|/true  verg   ba_z |' % r[0] for r in runs))
for t in np.arange(np.ceil(t0) + 0.5, t0 + tend, 1.0):
    if t - 0.5 < gt[0]: continue
    v = gv(t); z = np.interp(t, gt, gp[:, 2]) + h0
    line = '%5.1f  %6.1f %5.2f %5.2f |' % (t, z, v[2], np.linalg.norm(v))
    for tag, e, s in runs:
        m = (e[:, 0] >= t - 0.5) & (e[:, 0] < t + 0.5); ms = (s[:, 0] >= t - 0.5) & (s[:, 0] < t + 0.5)
        ve = np.linalg.norm(e[m, 8:11].mean(axis=0))
        line += ' %18.3f %6.2f %6.3f |' % (ve / np.linalg.norm(v) if np.linalg.norm(v) > 0.3 else float('nan'), np.median(s[ms, 8] - s[ms, 2]) * 1e3, np.median(s[ms, 15]))
    print(line)
