# the relative errors of rpg_trajectory_evaluation's own functions on (groundtruth.txt, srif trajectory)
import sys, os
sys.path[:0] = [p for p in os.environ.get('SRIF_PYLIBS', '').split(':') if p]   # where numpy is, when python3 -I does not see it
sys.path.insert(0, os.path.join(os.environ['RPG_EVAL'], 'src/rpg_trajectory_evaluation'))   # RPG_EVAL: a clone of rpg_trajectory_evaluation
import numpy as np
import trajectory_utils as tu
import compute_trajectory_errors as cte
import associate_timestamps as assoc
gt = np.loadtxt(sys.argv[1]); es = np.loadtxt(sys.argv[2])
# srif: t p(3) q(w x y z) -> toolbox layout t p qx qy qz qw
es = np.column_stack([es[:, 0], es[:, 1:4], es[:, 5:8], es[:, 4]])
# associate() of the toolbox is O(N*M); restrict the ground truth to candidates first (same result: max_diff 0.02)
m = assoc.associate(list(es[:, 0]), list(gt[:, 0]), 0.0, 0.02) if len(gt) * len(es) < 3e7 else None
if m is None:
    m = []
    used = set()
    cand = []
    for i, a in enumerate(es[:, 0]):
        lo, hi = np.searchsorted(gt[:, 0], [a - 0.02, a + 0.02])
        for j in range(lo, hi):
            if abs(a - gt[j, 0]) < 0.02:
                cand.append((abs(a - gt[j, 0]), i, j))
    cand.sort()
    ue, ug = set(), set()
    for d, i, j in cand:
        if i not in ue and j not in ug:
            ue.add(i); ug.add(j); m.append((i, j))
    m.sort()
ie = [a for a, b in m]; ig = [b for a, b in m]
p_es, q_es, p_gt, q_gt = es[ie, 1:4], es[ie, 4:8], gt[ig, 1:4], gt[ig, 4:8]
acc = tu.get_distance_from_start(p_gt)
print('matched', len(m), 'path', acc[-1])
allp, allr = [], []
for L in [40.0, 60.0, 80.0, 100.0, 120.0]:
    _, et, etp, eyaw, egrav, erot, erdm = cte.compute_relative_error(p_es, q_es, p_gt, q_gt, np.eye(4), L, 0.2 * L, acc, 1.0)
    print('%6.0f %6d trans mean %.4f median %.4f rmse %.4f perc %.4f rot %.4f degpm %.5f yaw %.4f grav %.4f' % (L, len(et), et.mean(), np.median(et), np.sqrt((et**2).mean()), etp.mean(), erot.mean(), erdm.mean(), eyaw.mean(), egrav.mean()))
    allp += list(etp); allr += list(erdm)
print('overall trans %.4f %% rot %.5f deg/m samples %d' % (np.mean(allp), np.mean(allr), len(allp)))
