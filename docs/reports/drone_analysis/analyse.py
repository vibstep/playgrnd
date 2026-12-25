# analyse.py <mocap csv> <trajectory> [<largest time difference s, default 2e-3>] : positions of a flight run against the ground truth:
# rmse after a rigid and after a similarity fit, estimated / true distance over 20 s by part of the flight, heights, and the rotation
# between the two body frames with its scatter
import sys
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
gtf, estf = sys.argv[1:3]
g = np.loadtxt(gtf, delimiter=',', comments='#'); gt = g[:, 0] * 1e-9; gp = g[:, 1:4]; gq = g[:, [5, 6, 7, 4]]   # xyzw
e = np.loadtxt(estf, usecols=range(8)); et = e[:, 0]; ep = e[:, 1:4]; eq = e[:, [5, 6, 7, 4]]   # the file: t x y z qw qx qy qz
def R(q):
    x, y, z, w = q / np.linalg.norm(q)
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)], [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)], [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])
# pairs: the estimate at the ground truth's times (the same image times)
j = np.searchsorted(et, gt); j = np.clip(j, 1, len(et) - 1); j = np.where(np.abs(et[j - 1] - gt) < np.abs(et[j] - gt), j - 1, j)
ok = np.abs(et[j] - gt) < float(sys.argv[3]) if len(sys.argv) > 3 else np.abs(et[j] - gt) < 2e-3
G, P, T, J = gp[ok], ep[j[ok]], gt[ok], j[ok]
print('%d ground-truth poses with an estimate at their time (of %d); %.1f s; path %.1f m' % (ok.sum(), len(gt), T[-1] - T[0], np.linalg.norm(np.diff(G, axis=0), axis=1).sum()))
def umeyama(P, G, scale):
    mp, mg = P.mean(0), G.mean(0); H = (G - mg).T @ (P - mp) / len(P)
    U, D, Vt = np.linalg.svd(H); S = np.eye(3)
    if np.linalg.det(U) * np.linalg.det(Vt) < 0: S[2, 2] = -1
    Rm = U @ S @ Vt; s = (D * np.diag(S)).sum() / ((P - mp) ** 2).sum(1).mean() if scale else 1.0
    return Rm, mg - s * Rm @ mp, s
for sc in (False, True):
    Rm, t, s = umeyama(P, G, sc); A = (s * (Rm @ P.T)).T + t; d = A - G
    print('%s: rmse %.3f m (horizontal %.3f, vertical %.3f), scale %.4f, largest %.2f m' % ('sim3' if sc else 'se3 ', np.sqrt((d ** 2).sum(1).mean()), np.sqrt((d[:, :2] ** 2).sum(1).mean()), np.sqrt((d[:, 2] ** 2).mean()), s, np.sqrt((d ** 2).sum(1)).max()))
Rm, t, s = umeyama(P, G, False); A = (Rm @ P.T).T + t
# scale by parts: length of the estimate's displacement over 20 s against the ground truth's
print('estimated / true distance between poses 20 s apart, by part of the flight:')
k = int(round(20 / np.median(np.diff(T)))); r = []
for i in range(0, len(T) - k):
    dg = np.linalg.norm(G[i + k] - G[i]); de = np.linalg.norm(P[i + k] - P[i])
    if dg > 20: r.append((T[i] - T[0], de / dg))
r = np.array(r)
for a in range(0, int(r[-1, 0]) + 1, 40):
    m = (r[:, 0] >= a) & (r[:, 0] < a + 40)
    if m.sum(): print('  %3d-%3d s: %.4f (%d)' % (a, a + 40, np.median(r[m, 1]), m.sum()))
print('  all: median %.4f' % np.median(r[:, 1]))
# vertical: height difference between the highest part and the start / the end
print('height: ground truth %.2f .. %.2f, estimate (aligned) %.2f .. %.2f' % (G[:, 2].min(), G[:, 2].max(), A[:, 2].min(), A[:, 2].max()))
# the rotation between the two body frames: R_gt^T Rm R_est, should be constant
X = np.array([R(gq[ok][i]).T @ Rm @ R(eq[J[i]]) for i in range(len(T))])
Xm = X.mean(0); U, _, Vt = np.linalg.svd(Xm); Xm = U @ Vt
ang = np.array([np.degrees(np.arccos(np.clip((np.trace(Xm.T @ x) - 1) / 2, -1, 1))) for x in X])
np.set_printoptions(precision=4, suppress=True)
print('rotation ground-truth frame <- estimate frame (mean):'); print(Xm)
print('scatter about it: rms %.3f deg, largest %.3f deg' % (np.sqrt((ang ** 2).mean()), ang.max()))
