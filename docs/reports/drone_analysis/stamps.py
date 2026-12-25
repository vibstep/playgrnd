# stamps.py <ROS 1 bag> : per topic the differences of consecutive header stamps, gaps of the sequence numbers, record time minus stamp;
# right minus left image stamp by index (reads the bag with tools/rosbag1.py)
import sys, struct
sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '../../../tools'))
import rosbag1
L, R, I, G = [], [], [], []
for topic, typ, trec, b in rosbag1.messages(sys.argv[1]):
    seq, s, ns = struct.unpack_from('<III', b, 0); t = s * 1000000000 + ns
    (L if topic.startswith('/left') else R if topic.startswith('/right') else I if typ == 'sensor_msgs/Imu' else G).append((t, trec, seq))
def stats(name, a):
    d = sorted((a[i + 1][0] - a[i][0]) * 1e-6 for i in range(len(a) - 1))
    n = len(d)
    print(name, len(a), 'dt ms: min %.3f p1 %.3f med %.3f p99 %.3f max %.3f' % (d[0], d[n // 100], d[n // 2], d[n * 99 // 100], d[-1]), 'seq gaps', sum(1 for i in range(len(a) - 1) if a[i + 1][2] != a[i][2] + 1),
          'record-header ms: med %.2f' % sorted((x[1] - x[0]) * 1e-6 for x in a)[len(a) // 2])
stats('left', L); stats('right', R); stats('imu', I); stats('gnss', G)
d = sorted((R[i][0] - L[i][0]) * 1e-6 for i in range(min(len(L), len(R))))
n = len(d); print('right - left by index, ms: min %.3f p5 %.3f med %.3f p95 %.3f max %.3f' % (d[0], d[n // 20], d[n // 2], d[n * 19 // 20], d[-1]))
print('by seq equal:', sum(1 for i in range(n) if L[i][2] == R[i][2]), 'of', n)
import collections
h = collections.Counter(round((R[i][0] - L[i][0]) * 1e-6) for i in range(n)); print(sorted(h.items()))
# image stamp against the IMU grid
it = [x[0] for x in I]; import bisect
ph = collections.Counter()
for t, _, _ in L:
    j = bisect.bisect_left(it, t)
    if 0 < j < len(it): ph[round(min(t - it[j - 1], it[j] - t) * 1e-6)] += 1
print('left stamp to nearest imu stamp, ms:', sorted(ph.items()))
print('first/last: left %.3f %.3f imu %.3f %.3f' % (L[0][0] * 1e-9, L[-1][0] * 1e-9, I[0][0] * 1e-9, I[-1][0] * 1e-9))
dl = [(L[i + 1][0] - L[i][0]) * 1e-6 for i in range(len(L) - 1)]
print('left dt histogram (ms):', sorted(collections.Counter(round(x) for x in dl).items()))
