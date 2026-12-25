"""flight_td.py <tracks file> <imu0/data.csv> [<first s> <last s>] : the time of the images against the inertial samples.

From the tracks of the first camera (srif-track, normalised image coordinates) the rotation of the image between
consecutive frames against the same angle from the gyroscope over [t_k + tau, t_k+1 + tau]: the tau with the
smallest squared difference. A positive tau: the images were taken later than their times say (give the converter
TD = -tau). Two estimates: (1) the rotation about the optical axis (a similarity fitted to the tracks), which the
motion over a flat scene does not imitate; (2) the displacement of the image centre, about the two other axes, with
the slow part taken out (the motion over the ground): a multirotor's roll and pitch change fast, and the minimum is
several times sharper.
"""
import sys, math, bisect

def main():
    trk, imuf = sys.argv[1:3]
    lo, hi = (float(sys.argv[3]), float(sys.argv[4])) if len(sys.argv) > 4 else (0.0, 1e18)
    rbc = None; frames = []; cur = None
    for ln in open(trk, errors='replace'):
        p = ln.split()
        if not p: continue
        if p[0] == 'E' and rbc is None: rbc = [float(x) for x in p[1:10]]
        elif p[0] == 'F': cur = {}; frames.append((float(p[1]), cur))
        elif cur is not None and len(p) >= 4 and p[1] == '0':
            try: cur[int(p[0])] = (float(p[2]), float(p[3]))
            except ValueError: pass
    t0 = frames[0][0]
    # the gyroscope in the camera's axes (the columns of the camera-to-body rotation), integrated
    axes = [(rbc[c], rbc[3 + c], rbc[6 + c]) for c in range(3)]
    ti = []; gi = [[0.0], [0.0], [0.0]]; prev = None
    for ln in open(imuf):
        if ln.startswith('#'): continue
        p = ln.split(',')
        t = int(p[0]) * 1e-9 - t0; g = [float(p[1]), float(p[2]), float(p[3])]
        w = [a[0] * g[0] + a[1] * g[1] + a[2] * g[2] for a in axes]
        if prev is not None:
            for c in range(3): gi[c].append(gi[c][-1] + 0.5 * (w[c] + prev[1][c]) * (t - prev[0]))
        ti.append(t); prev = (t, w)
    def ang(t, c):
        j = bisect.bisect_right(ti, t)
        if j <= 0 or j >= len(ti): return None
        f = (t - ti[j - 1]) / (ti[j] - ti[j - 1]); return gi[c][j - 1] + f * (gi[c][j] - gi[c][j - 1])
    # per pair of consecutive frames: the rotation of the image about the optical axis (a similarity fitted to the
    # tracks) and the mean displacement of the tracks within 0.5 of the axis
    obs = []
    for k in range(len(frames) - 1):
        (ta, a), (tb, b) = frames[k], frames[k + 1]
        if ta - t0 < lo or tb - t0 > hi: obs.append(None); continue
        ids = [i for i in a if i in b]
        if len(ids) < 30: obs.append(None); continue
        n = len(ids)
        ca = (sum(a[i][0] for i in ids) / n, sum(a[i][1] for i in ids) / n); cb = (sum(b[i][0] for i in ids) / n, sum(b[i][1] for i in ids) / n)
        s = c = 0.0
        for i in ids:
            ux, uy = a[i][0] - ca[0], a[i][1] - ca[1]; vx, vy = b[i][0] - cb[0], b[i][1] - cb[1]
            s += ux * vy - uy * vx; c += ux * vx + uy * vy
        near = [i for i in ids if a[i][0] ** 2 + a[i][1] ** 2 < 0.25] or ids
        obs.append((ta - t0, tb - t0, math.atan2(s, c), sum(b[i][0] - a[i][0] for i in near) / len(near), sum(b[i][1] - a[i][1] for i in near) / len(near)))
    def scan(cost_at):
        res = [(ms,) + cost_at(ms * 1e-3) for ms in range(-150, 151)]
        i = min(range(len(res)), key=lambda j: res[j][1])
        sub = 0.0
        if 0 < i < len(res) - 1:
            a, b, c = res[i - 1][1], res[i][1], res[i + 1][1]; sub = 0.5 * (a - c) / (a - 2 * b + c)
        return res, i, res[i][0] + sub
    # (1) about the optical axis
    def cost_z(tau):
        sxy = sxx = syy = 0.0; m = 0
        for o in obs:
            if o is None: continue
            g0, g1 = ang(o[0] + tau, 2), ang(o[1] + tau, 2)
            if g0 is None or g1 is None: continue
            g = g1 - g0; sxy += g * o[2]; sxx += g * g; syy += o[2] * o[2]; m += 1
        k = sxy / sxx
        return (syy - k * sxy) / m, k, m
    res, i, tau = scan(cost_z)
    print('about the optical axis: %d frame pairs; tau = %.2f ms (image angle = %.4f x gyroscope angle, rms difference %.3f mrad per frame; at tau = 0: %.3f mrad)'
          % (res[i][3], tau, res[i][2], 1e3 * math.sqrt(res[i][1]), 1e3 * math.sqrt(res[150][1])))
    # (2) about the two other axes: the displacement of the image centre, less the mean of its two neighbours in time
    # (what the motion over the ground adds changes slowly), against the same of the gyroscope's two angles
    trip = [k for k in range(1, len(obs) - 1) if obs[k - 1] and obs[k] and obs[k + 1]]
    hm = [(obs[k][3] - 0.5 * (obs[k - 1][3] + obs[k + 1][3]), obs[k][4] - 0.5 * (obs[k - 1][4] + obs[k + 1][4])) for k in trip]
    def cost_xy(tau):
        def d(k, c):
            g0, g1 = ang(obs[k][0] + tau, c), ang(obs[k][1] + tau, c)
            return None if g0 is None or g1 is None else g1 - g0
        A = [[0.0] * 2 for _ in range(2)]; B = [[0.0] * 2 for _ in range(2)]; yy = 0.0; m = 0
        for (hx, hy), k in zip(hm, trip):
            v = [[d(j, c) for c in range(2)] for j in (k - 1, k, k + 1)]
            if any(x is None for r in v for x in r): continue
            g = [v[1][c] - 0.5 * (v[0][c] + v[2][c]) for c in range(2)]
            for r in range(2):
                for c in range(2): A[r][c] += g[r] * g[c]
                B[0][r] += hx * g[r]; B[1][r] += hy * g[r]
            yy += hx * hx + hy * hy; m += 1
        det = A[0][0] * A[1][1] - A[0][1] * A[1][0]
        M = [[(B[r][0] * A[1][1] - B[r][1] * A[1][0]) / det, (B[r][1] * A[0][0] - B[r][0] * A[0][1]) / det] for r in range(2)]
        fit = sum(M[r][c] * B[r][c] for r in range(2) for c in range(2))
        return (yy - fit) / m, M, m
    res, i, tau = scan(cost_xy)
    M = res[i][2]
    print('about the two other axes: %d frames; tau = %.2f ms (image displacement = [%.3f %.3f; %.3f %.3f] x gyroscope angles, rms difference %.3f mrad per frame; at tau = 0: %.3f mrad)'
          % (res[i][3], tau, M[0][0], M[0][1], M[1][0], M[1][1], 1e3 * math.sqrt(res[i][1]), 1e3 * math.sqrt(res[150][1])))
    print('  rms difference (mrad) at tau = ' + ', '.join('%d ms: %.3f' % (res[j][0], 1e3 * math.sqrt(res[j][1])) for j in range(i - 12, i + 13, 3) if 0 <= j < len(res)))

main()
