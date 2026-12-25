"""parallax.py <tracks> <first s> <last s>: per track of camera 0, life in frames and the displacement in the image
from first to last observation (focal length 448 px), against the stereo disparity of the same points."""
import sys
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
trk, a, b = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]); F = 448.0
first, last, n, disp = {}, {}, {}, {}
t = None; other = {}
for ln in open(trk, errors='replace'):
    p = ln.split()
    if not p: continue
    if p[0] == 'F':
        t = float(p[1]); other = {}; continue
    if t is None or t < a or t > b or len(p) < 4 or p[1] not in ('0', '1'): continue
    try: i, x, y = int(p[0]), float(p[2]), float(p[3])
    except ValueError: continue
    if p[1] == '0':
        if i not in first: first[i] = (t, x, y); n[i] = 0
        last[i] = (t, x, y); n[i] += 1; other[i] = (x, y)
    elif i in other:
        disp.setdefault(i, []).append(np.hypot(other[i][0] - x, other[i][1] - y) * F)
life = np.array([n[i] for i in first]); mv = np.array([np.hypot(last[i][1] - first[i][1], last[i][2] - first[i][2]) * F for i in first])
dd = np.array([np.median(disp[i]) for i in disp])
print('%d tracks; life in frames: median %.0f, mean %.1f, 90 %% %.0f; share of the observations in tracks longer than 50 frames %.0f %%' % (len(life), np.median(life), life.mean(), np.percentile(life, 90), 100 * life[life > 50].sum() / life.sum()))
print('displacement first to last (px): median %.1f, mean %.1f, 90 %% %.0f; weighted by observations: median %.0f' % (np.median(mv), mv.mean(), np.percentile(mv, 90), np.median(np.repeat(mv, life))))
print('stereo displacement of the same point between the two cameras (px, raw normalised coordinates x 448, includes the cameras\' relative rotation): median %.2f, 10-90 %% %.2f .. %.2f (%d points)' % (np.median(dd), np.percentile(dd, 10), np.percentile(dd, 90), len(dd)))
