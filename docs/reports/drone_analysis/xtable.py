# xtable.py <tracks directory> [<suffix of the whole-recording logs> <suffix of the live logs>] : the live stereo fit of each causal tracks log against the fit over the whole recording (markdown rows + ranges)
import re, sys
R = sys.argv[1].rstrip('/') + '/'   # work/tracks/uzhfpv
SB, SL = (sys.argv[2], sys.argv[3]) if len(sys.argv) > 3 else ('_batch_st', '_st')   # tracks.sh: CAUSAL=0 writes <seq>_batch_st, the default <seq>_st
seqs = 'outdoor_forward_1 outdoor_forward_3 outdoor_forward_5 outdoor_45_1 indoor_forward_3 indoor_forward_5 indoor_forward_6 indoor_forward_7 indoor_forward_9 indoor_forward_10 indoor_45_2 indoor_45_4 indoor_45_9 indoor_45_12 indoor_45_13 indoor_45_14'.split()
mx = [0, 0, 0]; fr = []; sc = [[], [], []]
for s in seqs:
    b = open(R + s + SB + '.klt.log', errors='replace').read(); l = open(R + s + SL + '.klt.log', errors='replace').read()
    bb = [float(x) for x in re.search(r'cross-camera calibration: .*rotated by ([-0-9. ]+) mrad', b).group(1).split()]
    m = re.search(r'calibration, live: (\d+) matches of (\d+) frames with image motion \((\d+) written\), (\d+) fits accepted; used from frame (\d+) on \(([-0-9. ]+) mrad then\), in (\d+) frames; at the end ([-0-9. ]+) mrad, scatter of the fits ([0-9. ]+)', l)
    le = [float(x) for x in m.group(8).split()]; ss = [float(x) for x in m.group(9).split()]
    wb = re.search(r'cross-camera matching:.*within 1.5 px (\d+) %', b).group(1); wl = re.search(r'cross-camera matching:.*within 1.5 px (\d+) %', l).group(1)
    nb = re.search(r'stereo: (\d+)', b).group(1); nl = re.search(r'stereo: (\d+)', l).group(1)
    for x in range(3): mx[x] = max(mx[x], abs(bb[x] - le[x])); sc[x].append(ss[x])
    fr.append(int(m.group(5)))
    print('| %s | %.2f %.2f %.2f | %.2f %.2f %.2f | %s %%, %s per frame | %s %%, %s per frame |' % (s, bb[0], bb[1], bb[2], le[0], le[1], le[2], wb, nb, wl, nl))
print('largest difference per axis', mx, 'first use frame', min(fr), max(fr), 'i.e. s after first image', 1.2 + min(fr) / 30, 1.2 + max(fr) / 30)
print('scatter ranges', [(min(v), max(v)) for v in sc])
