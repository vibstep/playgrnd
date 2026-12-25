# quiet.py <mav0> ... : the score of srif-track's "quietest second" for the windows of the first 4 s
import sys, math
for m in sys.argv[1:]:
    tc0 = None
    for l in open(m + '/cam0/data.csv'):
        if not l.startswith('#'):
            tc0 = int(l.split(',')[0]) * 1e-9; break
    t = []; d = []
    for l in open(m + '/imu0/data.csv'):
        if l.startswith('#'): continue
        f = l.split(',')
        ts = int(f[0]) * 1e-9
        if ts > tc0 + 6: break
        t.append(ts); d.append([float(x) for x in f[1:7]])
    df = sorted(t[i] - t[i-1] for i in range(1, min(len(t), 2000)))
    rate = 1 / df[len(df)//2]; win = round(rate) if rate >= 400 else 200; wst = max(win // 10, 1)
    def sd(i, c0):
        b = 0
        for c in range(c0, c0 + 3):
            v = [r[c] for r in d[i:i+win]]; mu = sum(v) / win
            b = max(b, math.sqrt(sum((x - mu) ** 2 for x in v) / win))
        return b
    out = []; i = 0
    while i + win < len(t):
        ts = t[i]
        if tc0 <= ts and ts + 1 <= tc0 + 4:
            out.append((ts + 1 - tc0, sd(i, 0) / 0.05 + sd(i, 3) / 0.3, sd(i, 0), sd(i, 3)))
        i += wst
    best = min(out, key=lambda o: o[1])
    first = {thr: next((o[0] for o in out if o[1] < thr), None) for thr in (0.2, 0.3, 0.5)}
    print('%-20s rate %4.0f first window %.2f s score %.3f (gyro %.4f acc %.3f) | best %.3f at %.2f s | first below 0.2/0.3/0.5: %s' % (
        m.split('/')[-2], rate, out[0][0], out[0][1], out[0][2], out[0][3], best[1], best[0], ' '.join('-' if v is None else '%.2f' % v for v in first.values())))
