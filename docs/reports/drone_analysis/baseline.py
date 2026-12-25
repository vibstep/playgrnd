"""baseline.py <tracks> <mocap csv> : the stereo baseline from the disparity of the ground against the height of the
ground truth. Per frame the median of x0 - x1 (normalised coordinates, cross-camera matches near the image centre)
= b / (z_gt + h0) + c over the frames with a ground-truth pose: b, c by least squares for each h0, h0 by search."""
import sys
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
trk, gtf = sys.argv[1:3]
g = np.loadtxt(gtf, delimiter=',', comments='#'); gt = g[:, 0] * 1e-9; gz = g[:, 3]
fr = []; cur = None
for ln in open(trk, errors='replace'):
    p = ln.split()
    if not p: continue
    if p[0] == 'F': cur = ({}, {}); fr.append((float(p[1]), cur))
    elif cur is not None and len(p) >= 4 and p[1] in ('0', '1'):
        try: cur[int(p[1])][int(p[0])] = (float(p[2]), float(p[3]))
        except ValueError: pass
T, D, Dy, N = [], [], [], []
for t, (a, b) in fr:
    ids = [i for i in a if i in b and a[i][0] ** 2 + a[i][1] ** 2 < 0.09]
    if len(ids) < 15: continue
    T.append(t); D.append(np.median([a[i][0] - b[i][0] for i in ids])); Dy.append(np.median([a[i][1] - b[i][1] for i in ids])); N.append(len(ids))
T, D, Dy = np.array(T), np.array(D), np.array(Dy)
j = np.clip(np.searchsorted(gt, T), 1, len(gt) - 1)
w = (T - gt[j - 1]) / (gt[j] - gt[j - 1]); ok = (T >= gt[0]) & (T <= gt[-1]) & (gt[j] - gt[j - 1] < 1.0)
Z = (gz[j - 1] + w * (gz[j] - gz[j - 1]))[ok]; D = D[ok]; Dy = Dy[ok]; T = T[ok]
print('%d frames with matches near the centre and a ground-truth height; height (above the first pose) %.1f .. %.1f m; x0 - x1 %.5f .. %.5f' % (len(T), Z.min(), Z.max(), D.min(), D.max()))
def fit(h0, m):
    A = np.c_[1.0 / (Z[m] + h0), np.ones(m.sum())]; x, res, *_ = np.linalg.lstsq(A, D[m], rcond=None)
    r = A @ x - D[m]; return x, np.sqrt((r ** 2).mean())
for name, m in (('all', np.ones(len(T), bool)), ('first third', T < T[0] + (T[-1] - T[0]) / 3), ('last third', T > T[0] + 2 * (T[-1] - T[0]) / 3)):
    if (Z[m].max() - Z[m].min()) < 15: print(name, ': height range too small'); continue
    hs = np.arange(max(0.5, -Z[m].min() + 0.5), 60, 0.05); r = [fit(h, m)[1] for h in hs]; h0 = hs[int(np.argmin(r))]
    x, rm = fit(h0, m)
    print('%-11s: ground %.2f m below the first pose, baseline %.1f mm, offset %.3f mrad, rms %.4f mrad (%d frames; heights above ground %.1f .. %.1f m)' % (name, h0, x[0] * 1e3, x[1] * 1e3, rm * 1e3, m.sum(), (Z[m] + h0).min(), (Z[m] + h0).max()))
    for hh in (h0 - 1, h0 + 1):
        x2, r2 = fit(hh, m); print('              with the ground at %.2f m: baseline %.1f mm, rms %.4f mrad' % (hh, x2[0] * 1e3, r2 * 1e3))
