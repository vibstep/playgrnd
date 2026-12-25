"""cut_sum.py <mocap csv> <tracks> <tag[:calset]>... : for runs work/out/masala_100_4_<tag>.{txt,states}: height
gained in the climb (t 18..48 s) estimated / true, path length 55..114 s estimated / true (1 s steps), medians over
60..114 s of the rotation of camera 1 in camera 0 (mrad, full composition) and of th0."""
import sys
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]; sys.path.insert(0, __file__.rsplit('/', 1)[0])   # SRIF_PYLIBS: where numpy is, when python3 -I does not see it
import numpy as np, relrot
g = np.loadtxt(sys.argv[1], delimiter=',', comments='#'); gt = g[:, 0] * 1e-9; gp = g[:, 1:4]
def at(t, tt, pp): return np.array([np.interp(t, tt, pp[:, k]) for k in range(3)]).T
for a in sys.argv[3:]:
    tag, cs = (a.split(':') + [None])[:2]; R = relrot.factory(sys.argv[2], cs)
    e = np.loadtxt('work/out/masala_100_4_%s.txt' % tag, usecols=range(4)); s = np.loadtxt('work/out/masala_100_4_%s.states' % tag)
    dz = (at([48.0], e[:, 0], e[:, 1:4]) - at([18.0], e[:, 0], e[:, 1:4]))[0]; dzt = (at([48.0], gt, gp) - at([18.0], gt, gp))[0]
    ts = np.arange(55.0, min(114.0, e[-1, 0]), 1.0)
    le = np.linalg.norm(np.diff(at(ts, e[:, 0], e[:, 1:4]), axis=0), axis=1).sum(); lt = np.linalg.norm(np.diff(at(ts, gt, gp), axis=0), axis=1).sum()
    m = (s[:, 0] > 60) & (s[:, 0] < 114); d = np.median(relrot.rel(R, s[m, 1:4], s[m, 7:10]), axis=0); t0 = np.median(s[m, 1:4], axis=0) * 1e3; ba = np.median(s[m, 13:16], axis=0)
    print('%-6s climb %.4f  cruise path %.4f | cam1 in cam0 %6.3f %6.3f %6.3f | th0 %6.2f %6.2f %6.2f | ba %6.3f %6.3f %6.3f' % (tag, dz[2] / dzt[2], le / lt, *d, *t0, *ba))
