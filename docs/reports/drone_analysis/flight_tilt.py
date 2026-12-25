# flight_tilt.py <flight sequence dir> <out prefix, e.g. work/out/masala_60_4> <tag> ... : the body's vertical from the inertial unit's own
# attitude (unit_attitude.csv) against each run's (<prefix>_<tag>.txt), in mrad about body x and y, every 20 s, next to th0 and ba of
# the run's state log (<prefix>_<tag>.states); then the yaw history of the flight. For the start of a run: a copy with
# np.arange(t0 + 1, min(t1, t0 + 100), 6.0) in place of np.arange(t0 + 5, t1, 20.0).
import sys
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
seq, out = sys.argv[1], sys.argv[2]; tags = sys.argv[3:]
def R(q):  # w x y z
    w, x, y, z = q / np.linalg.norm(q)
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)], [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)], [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])
X = np.loadtxt(seq + '/unit_attitude.csv', delimiter=',', comments='#'); xt = X[:, 0] * 1e-9
imu = np.loadtxt(seq + '/mav0/imu0/data.csv', delimiter=',', comments='#')
def up_unit(t):
    i = min(np.searchsorted(xt, t), len(xt) - 1); return R(X[i, 1:5]).T @ np.array([0, 0, 1.0]), R(X[i, 1:5])
print('time | unit: yaw deg, speed-free tilt of the body deg |' + ''.join(' %s: up in body, estimate - unit (mrad x y) | th0 (mrad) | ba (m/s2) |' % t for t in tags))
runs = {}
for tag in tags:
    e = np.loadtxt('%s_%s.txt' % (out, tag), usecols=range(8))
    try: st = np.loadtxt('%s_%s.states' % (out, tag))
    except Exception: st = None
    runs[tag] = (e, st)
t0 = runs[tags[0]][0][0, 0]; t1 = runs[tags[0]][0][-1, 0]
rows = []
for t in np.arange(t0 + 5, t1, 20.0):
    ub, Rx = up_unit(t); yaw = np.degrees(np.arctan2(Rx[1, 0], Rx[0, 0])); tilt = np.degrees(np.arccos(ub[2]))
    line = '%6.1f | %7.1f %5.2f |' % (t, yaw, tilt)
    for tag in tags:
        e, st = runs[tag]
        i = min(np.searchsorted(e[:, 0], t), len(e) - 1); ue = R(e[i, 4:8]).T @ np.array([0, 0, 1.0])
        d = (ue - ub) * 1e3
        line += ' %7.1f %7.1f |' % (d[0], d[1])
        if st is not None:
            j = min(np.searchsorted(st[:, 0], t), len(st) - 1)
            line += ' %6.1f %6.1f %6.1f | %6.3f %6.3f %6.3f |' % (st[j, 1] * 1e3, st[j, 2] * 1e3, st[j, 3] * 1e3, st[j, 13], st[j, 14], st[j, 15])
            rows.append((tag, d[0], d[1], st[j, 1] * 1e3, st[j, 2] * 1e3, st[j, 13], st[j, 14]))
    print(line)
# yaw excursions of the flight
yaws = np.unwrap(np.array([np.arctan2(R(q)[1, 0], R(q)[0, 0]) for q in X[::20, 1:5]]))
tt = xt[::20]; m = (tt > t0) & (tt < t1)
print('yaw of the unit over the run: from %.0f to %.0f deg; range %.0f deg; time with |yaw rate| > 5 deg/s: %.1f s of %.1f s' % (np.degrees(yaws[m][0]), np.degrees(yaws[m][-1]), np.degrees(yaws[m].max() - yaws[m].min()), (np.abs(np.gradient(yaws[m], tt[m])) > np.radians(5)).sum() * (tt[1] - tt[0]), tt[m][-1] - tt[m][0]))
h, _ = np.histogram(np.degrees(yaws[m]) % 360, bins=12, range=(0, 360)); print('time share per 30 deg of heading (%):', ' '.join('%.0f' % (100 * x / h.sum()) for x in h))
