# stamps2.py <ROS 1 bag> <cache file> : the regular clock under stamps that are times of arrival: a line through the earliest stamps
# against the sequence number, per stream; periods, their ratio, the delays, and the lowest residual in eight parts of the recording
import sys, struct, pickle, os
sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '../../../tools'))
import rosbag1
c = sys.argv[2]
if not os.path.exists(c):
    L, R, I = [], [], []
    for topic, typ, trec, b in rosbag1.messages(sys.argv[1]):
        seq, s, ns = struct.unpack_from('<III', b, 0); t = s * 1000000000 + ns
        if topic.startswith('/left'): L.append((t, trec, seq))
        elif topic.startswith('/right'): R.append((t, trec, seq))
        elif typ == 'sensor_msgs/Imu': I.append((t, trec, seq))
    pickle.dump((L, R, I), open(c, 'wb'))
L, R, I = pickle.load(open(c, 'rb'))
def env(a, name, nseg=8):
    n = len(a); t0 = a[0][0]
    x = [p[2] - a[0][2] for p in a]; y = [(p[0] - t0) * 1e-9 for p in a]
    # slope: least squares, then the line under all points with that slope; refine the slope on the points near it
    def ls(xs, ys):
        m = len(xs); sx = sum(xs); sy = sum(ys); sxx = sum(v * v for v in xs); sxy = sum(u * v for u, v in zip(xs, ys))
        b = (m * sxy - sx * sy) / (m * sxx - sx * sx); return b, (sy - b * sx) / m
    b, a0 = ls(x, y)
    for it in range(5):
        r = [yy - b * xx for xx, yy in zip(x, y)]; lo = min(r)
        near = [i for i in range(n) if r[i] - lo < 0.0005]
        b2, _ = ls([x[i] for i in near], [y[i] for i in near])
        b = b2
    r = [yy - b * xx for xx, yy in zip(x, y)]; lo = min(r)
    d = sorted((v - lo) * 1e3 for v in r)
    print('%s: period %.6f ms (%d near the envelope), delay above the envelope ms: med %.2f p90 %.2f p99 %.2f max %.2f' % (name, b * 1e3, len(near), d[n // 2], d[n * 9 // 10], d[n * 99 // 100], d[-1]))
    seg = [min(r[i * n // nseg:(i + 1) * n // nseg]) - lo for i in range(nseg)]
    print('   envelope of each of %d parts above the whole (ms): %s' % (nseg, ' '.join('%.3f' % (s * 1e3) for s in seg)))
    return b, lo + t0 * 1e-9, x
bi, ai, xi = env(I, 'imu')
bl, al, xl = env(L, 'left')
br, ar, xr = env(R, 'right')
print('camera period / imu period: left %.6f right %.6f' % (bl / bi, br / bi))
print('left envelope - imu envelope at the first image: %.3f ms (in imu periods: %.4f)' % (((al) - (ai)) * 1e3, (al - ai) / bi))
print('right - left envelope: %.3f ms' % ((ar - al) * 1e3))
# IMU bursts
import collections
dt = [(I[i + 1][0] - I[i][0]) * 1e-6 for i in range(len(I) - 1)]
print('imu dt > 5 ms:', sum(1 for v in dt if v > 5), ' histogram of burst lengths:', sorted(collections.Counter(len(g) for g in ''.join('B' if v > 5 else 's' for v in dt).split('B')).items())[:12])
