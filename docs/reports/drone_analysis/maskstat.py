# maskstat.py <out>_sd<cam>.npy ... : statistics of tstd.py's sd map: percentiles, the share and bounding box of pixels whose sd is below
# 0.15 to 0.5 of the median, and a coarse map of sd / median in cells of 40 px
import sys, os
sys.path[:0] = [p for p in __import__('os').environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
import numpy as np
for name in sys.argv[1:]:
    sd = np.load(name); mean = np.load(name.replace('_sd', '_mean'))
    med = np.median(sd)
    print(name.split('/')[-1], 'sd: median %.1f p5 %.1f p1 %.1f min %.1f | mean img median %.1f' % (med, np.percentile(sd, 5), np.percentile(sd, 1), sd.min(), np.median(mean)))
    for th in (0.15, 0.25, 0.35, 0.5):
        m = sd < th * med
        rows = np.where(m.any(1))[0]; cols = np.where(m.any(0))[0]
        print('   sd < %.2f median: %5.1f %% of the image; rows %s cols %s' % (th, 100 * m.mean(), (rows.min(), rows.max()) if len(rows) else None, (cols.min(), cols.max()) if len(cols) else None))
    # coarse map of sd/median, 16 x 12 cells
    h, w = sd.shape
    for y in range(0, h, 40):
        print('   ' + ' '.join('%4.2f' % (np.median(sd[y:y+40, x:x+40]) / med) for x in range(0, w, 40)))
