"""verg_t.py <tracks> <step s> <states>... : per step, the median rotation of camera 1 in camera 0 about camera 0's y
(mrad) of each state log."""
import sys
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]; sys.path.insert(0, __file__.rsplit('/', 1)[0])   # SRIF_PYLIBS: where numpy is, when python3 -I does not see it
import numpy as np, relrot
R = relrot.factory(sys.argv[1]); step = float(sys.argv[2]); ss = [np.loadtxt(f) for f in sys.argv[3:]]
t0 = min(s[0, 0] for s in ss); t1 = max(s[-1, 0] for s in ss)
for a in np.arange(t0, t1, step):
    line = '%6.0f' % a
    for s in ss:
        m = (s[:, 0] >= a) & (s[:, 0] < a + step)
        line += '  %7.3f' % (np.median(relrot.rel(R, s[m, 1:4][::4], s[m, 7:10][::4])[:, 1]) if m.sum() > 4 else float('nan'))
    print(line)
