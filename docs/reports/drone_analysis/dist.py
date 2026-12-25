import sys, bisect, math
# dist.py <mocap csv> <trajectory> ... : estimated / true distance, summed over consecutive ground-truth poses
gt = [(float(p[0]) * 1e-9, float(p[1]), float(p[2]), float(p[3])) for p in (l.split(',') for l in open(sys.argv[1]) if l[0] != '#')]
for f in sys.argv[2:]:
    est = [tuple(float(x) for x in l.split()[:4]) for l in open(f) if l[0] != '#']
    t = [e[0] for e in est]
    def at(x):
        i = bisect.bisect_left(t, x)
        if i <= 0 or i >= len(t): return None
        a, b = est[i - 1], est[i]; u = (x - a[0]) / (b[0] - a[0]) if b[0] > a[0] else 0
        if min(x - a[0], b[0] - x) > 0.2: return None
        return [a[k] + u * (b[k] - a[k]) for k in (1, 2, 3)]
    de = dg = 0.0; prev = None
    for g in gt:
        p = at(g[0])
        if p is None: prev = None; continue
        if prev is not None:
            de += math.dist(p, prev[0]); dg += math.dist(g[1:], prev[1])
        prev = (p, g[1:])
    print('%s: estimated / true path %.4f (%.1f m of %.1f m)' % (f.split('/')[-1], de / dg, de, dg))
