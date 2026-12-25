import sys
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
# verg.py <states> <t0> <t1> <cruise scale ratio> <height m>
st = np.loadtxt(sys.argv[1]); a, b, s, z = [float(x) for x in sys.argv[2:6]]
m = (st[:, 0] > a) & (st[:, 0] < b); th0 = np.median(st[m, 1:4], axis=0) * 1e3; th1 = np.median(st[m, 7:10], axis=0) * 1e3; d = (st[m, 7:10] - st[m, 1:4]) * 1e3
v = np.median(d[:, 1]); right = v - (s - 1) * 0.3003 / z * 1e3
print('%-34s th0 %6.2f %6.2f %6.2f  th1 %6.2f %6.2f %6.2f  th1-th0 %6.3f %6.3f %6.3f (sd of y %.3f)  scale %.4f -> vergence for scale 1: %.3f' % (sys.argv[1].split('/')[-1], *th0, *th1, *np.median(d, axis=0), d[:, 1].std(), s, right))
