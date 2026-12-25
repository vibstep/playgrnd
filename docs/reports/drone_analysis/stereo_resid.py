"""stereo_resid.py <tracks> <est txt> <states> <mocap csv> [fix_scale=1]
Is the stereo calibration right at height? Every track is triangulated from its camera-0 observations alone, on the
estimator's poses (motion parallax of hundreds of pixels), brought to the true scale with the ground truth (ratio of
5 s distances, per 30 s), and then predicted into camera 1. What the camera-1 observations say about position and
rotation of camera 1: fitted jointly, and the rotation alone per band of distance."""
import sys
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
trk, estf, stf, gtf = sys.argv[1:5]; use_gt = (sys.argv[5] if len(sys.argv) > 5 else '1') == '1'
def Rq(q):
    w, x, y, z = q / np.linalg.norm(q)
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)], [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)], [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])
def expr(v):
    th = np.linalg.norm(v)
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    if th < 1e-12: return np.eye(3) + K
    return np.eye(3) + np.sin(th) / th * K + (1 - np.cos(th)) / th ** 2 * K @ K
# ---- tracks
E = {}; frames = []
with open(trk, errors='replace') as f:
    for ln in f:
        p = ln.split()
        if not p: continue
        if p[0] in ('E', 'E1'): v = np.array(p[1:13], float); E[p[0]] = (v[:9].reshape(3, 3), v[9:])
        elif p[0] == 'F':
            t, ni, no = float(p[1]), int(p[2]), int(p[3])
            for _ in range(ni): next(f)
            ob = [next(f).split() for _ in range(no)]
            frames.append((t, ob))
Rb0, tb0 = E['E']; Rb1, tb1 = E['E1']
# ---- estimate, states, scale from the ground truth
e = np.loadtxt(estf, usecols=range(8)); st = np.loadtxt(stf)
g = np.loadtxt(gtf, delimiter=',', comments='#'); gt = g[:, 0] * 1e-9; gp = g[:, 1:4]
ts = np.arange(max(gt[0], e[0, 0]), min(gt[-1], e[-1, 0]), 5.0)
at = lambda t, tt, pp: np.array([np.interp(t, tt, pp[:, k]) for k in range(3)]).T
dg = np.linalg.norm(np.diff(at(ts, gt, gp), axis=0), axis=1); de = np.linalg.norm(np.diff(at(ts, e[:, 0], e[:, 1:4]), axis=0), axis=1)
sc_t, sc = [], []
for a in np.arange(ts[0], ts[-1] - 15, 10.0):
    m = (ts[:-1] >= a - 10) & (ts[:-1] < a + 20) & (dg > 2.5)
    if m.sum() >= 3: sc_t.append(a + 5); sc.append(de[m].sum() / dg[m].sum())
scale = (lambda t: np.interp(t, sc_t, sc)) if use_gt else (lambda t: 1.0)
print('scale of the estimate against the ground truth: %.4f .. %.4f (median %.4f)%s' % (min(sc), max(sc), np.median(sc), '' if use_gt else ' -- NOT used'))
# ---- per frame camera-0 pose, observations per track
tr = {}; fr = []
for t, ob in frames:
    i = np.searchsorted(e[:, 0], t); i = min(max(i, 0), len(e) - 1)
    if i > 0 and abs(e[i - 1, 0] - t) < abs(e[i, 0] - t): i -= 1
    if abs(e[i, 0] - t) > 2e-3: continue
    j = min(np.searchsorted(st[:, 0], t), len(st) - 1)
    Rwb = Rq(e[i, 4:8]); Rwc = Rwb @ Rb0 @ expr(st[j, 1:4]); c = e[i, 1:4] + Rwb @ tb0
    k = len(fr); fr.append((t, Rwc, c, Rwb, st[j, 1:4]))
    for o in ob:
        if len(o) < 4: continue
        tr.setdefault(int(o[0]), ([], []))[int(o[1])].append((k, float(o[2]), float(o[3])))
rows = []   # t, X in camera 0 (true scale), camera-1 observation, frame index
res0 = []   # camera-0 observation, residual of the triangulation (normalised)
for i, (o0, o1) in tr.items():
    if len(o0) < 15 or not o1: continue
    A = np.zeros((3, 3)); b = np.zeros(3); cs = []
    for k, x, y in o0:
        _, Rwc, c, _, _ = fr[k]; d = Rwc @ np.array([x, y, 1.0]); d /= np.linalg.norm(d)
        P = np.eye(3) - np.outer(d, d); A += P; b += P @ c; cs.append(c)
    cs = np.array(cs)
    if np.linalg.cond(A) > 1e4: continue
    X = np.linalg.solve(A, b); span = np.linalg.norm(cs.max(0) - cs.min(0)); dist = np.linalg.norm(X - cs.mean(0))
    if span / dist < 0.08: continue
    bad = False
    for k, x, y in o0:
        t, Rwc, c, _, _ = fr[k]; xc = Rwc.T @ (X - c)
        if xc[2] <= 0: bad = True; break
        res0.append((x, y, xc[0] / xc[2] - x, xc[1] / xc[2] - y))
    if bad: continue
    d1 = dict((k, (x, y)) for k, x, y in o1)
    for k, x, y in o0[::3]:
        if k in d1:
            t, Rwc, c, _, _ = fr[k]; xc = Rwc.T @ (X - c) / scale(t)
            rows.append((t, xc[0], xc[1], xc[2], d1[k][0], d1[k][1], k))
rows = np.array(rows); res0 = np.array(res0)
print('%d tracks, %d stereo observations used; distance %.1f .. %.1f m (median %.1f)' % (len(tr), len(rows), np.percentile(rows[:, 3], 1), np.percentile(rows[:, 3], 99), np.median(rows[:, 3])))
th0s = np.array([fr[int(k)][4] for k in rows[:, 6]])
def predict(par, R, th0):
    """camera-1 normalised coordinates: par = position change of camera 1 in the body (3, m), rotation of camera 1 (3, rad)"""
    R1 = Rb1 @ expr(par[3:6]); t1 = tb1 + par[0:3]
    out = np.empty((len(R), 2)); cache = {}
    for n in range(len(R)):
        key = tuple(th0[n])
        if key not in cache:
            R0 = Rb0 @ expr(th0[n]); cache[key] = (R1.T @ R0, R1.T @ (tb0 - t1))
        M, v = cache[key]; xc = M @ R[n, 1:4] + v; out[n] = xc[:2] / xc[2]
    return out
def fit(R, th0, free, x0=None, iters=6):
    par = np.zeros(6) if x0 is None else x0.copy(); free = np.array(free)
    for it in range(iters):
        r = (predict(par, R, th0) - R[:, 4:6]).ravel()
        s = 1.4826 * np.median(np.abs(r)); w = np.minimum(1.0, 2.5 * s / np.maximum(np.abs(r), 1e-12)) * (np.abs(r) < 8 * s)
        J = np.empty((len(r), len(free)))
        for a, k in enumerate(free):
            h = 1e-5; q = par.copy(); q[k] += h; J[:, a] = ((predict(q, R, th0) - R[:, 4:6]).ravel() - r) / h
        Jw = J * w[:, None]; dx = np.linalg.solve(Jw.T @ J, -Jw.T @ r); par[free] += dx
    r = (predict(par, R, th0) - R[:, 4:6])
    return par, r, s
sub = rows[:: max(1, len(rows) // 60000)]; ts0 = th0s[:: max(1, len(rows) // 60000)]
F = 448.0
p_rot, r, s = fit(sub, ts0, [3, 4, 5])
print('rotation of camera 1 alone (calibrated position): %.3f %.3f %.3f mrad; robust sd of the residual %.3f px' % (*(p_rot[3:] * 1e3), s * F))
print('   the estimator\'s state th1 (median over the run): %.3f %.3f %.3f mrad' % tuple(np.median(st[len(st) // 4: 3 * len(st) // 4, 7:10], axis=0) * 1e3))
p_all, r, s = fit(sub, ts0, [0, 1, 2, 3, 4, 5], p_rot)
print('position and rotation of camera 1: position change (body) %.1f %.1f %.1f mm (baseline %.1f -> %.1f mm); rotation %.3f %.3f %.3f mrad; residual %.3f px' % (*(p_all[:3] * 1e3), np.linalg.norm(tb1 - tb0) * 1e3, np.linalg.norm(tb1 + p_all[:3] - tb0) * 1e3, *(p_all[3:] * 1e3), s * F))
p_b, r, s = fit(sub, ts0, [1, 3, 4, 5], p_rot)
print('baseline length and rotation only: baseline %.1f mm; rotation %.3f %.3f %.3f mrad; residual %.3f px' % (np.linalg.norm(tb1 + p_b[:3] - tb0) * 1e3, *(p_b[3:] * 1e3), s * F))
print('per band of distance, rotation about the camera y axis (vergence) alone, the other two as in the first fit; calibrated position | with the fitted baseline:')
for lo, hi in ((0, 25), (25, 45), (45, 65), (65, 85), (85, 120)):
    m = (sub[:, 3] >= lo) & (sub[:, 3] < hi)
    if m.sum() < 300: continue
    q1, _, _ = fit(sub[m], ts0[m], [4], p_rot); x0 = p_b.copy(); q2, _, _ = fit(sub[m], ts0[m], [4], x0)
    print('  %3d - %3d m (%6d obs, median %.1f m): %.3f mrad (%.3f px) | %.3f mrad' % (lo, hi, m.sum(), np.median(sub[m, 3]), q1[4] * 1e3, (q1[4] - p_rot[4]) * F, q2[4] * 1e3))
print('per 40 s, the same (calibrated position):')
for a in np.arange(sub[:, 0].min(), sub[:, 0].max(), 40.0):
    m = (sub[:, 0] >= a) & (sub[:, 0] < a + 40)
    if m.sum() < 300: continue
    q1, _, _ = fit(sub[m], ts0[m], [4], p_rot)
    j = (st[:, 0] >= a) & (st[:, 0] < a + 40)
    print('  %5.0f s (median distance %5.1f m): fitted %.3f mrad | estimator\'s th1 y %.3f, th0 y %.3f' % (a, np.median(sub[m, 3]), q1[4] * 1e3, np.median(st[j, 8]) * 1e3, np.median(st[j, 2]) * 1e3))
# ---- residual maps (px) after the joint fit, by position in the image
r = (predict(p_b, sub, ts0) - sub[:, 4:6]) * F
print('camera 1, residual along x (the baseline) after the fit of baseline and rotation, mean per cell (px); columns x = -0.6 .. 0.6, rows y = -0.5 .. 0.5:')
xe = np.linspace(-0.66, 0.66, 7); ye = np.linspace(-0.55, 0.55, 6)
for a in range(5):
    print('   ' + ' '.join('%7.3f' % (np.mean(r[(sub[:, 4] >= xe[b]) & (sub[:, 4] < xe[b + 1]) & (sub[:, 5] >= ye[a]) & (sub[:, 5] < ye[a + 1]), 0]) if ((sub[:, 4] >= xe[b]) & (sub[:, 4] < xe[b + 1]) & (sub[:, 5] >= ye[a]) & (sub[:, 5] < ye[a + 1])).sum() > 50 else np.nan) for b in range(6)))
print('camera 0, residual of the triangulation from motion, mean per cell (px), x then y:')
for comp in (2, 3):
    for a in range(5):
        print('   ' + ' '.join('%7.3f' % (F * np.mean(res0[(res0[:, 0] >= xe[b]) & (res0[:, 0] < xe[b + 1]) & (res0[:, 1] >= ye[a]) & (res0[:, 1] < ye[a + 1]), comp]) if ((res0[:, 0] >= xe[b]) & (res0[:, 0] < xe[b + 1]) & (res0[:, 1] >= ye[a]) & (res0[:, 1] < ye[a + 1])).sum() > 50 else np.nan) for b in range(6)))
    print()
