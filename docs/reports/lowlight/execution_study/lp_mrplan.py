# lp_mrplan.py <seq> <previous trajectory (t p q_wxyz ...)> <out dir> : the schedule of the reduced oracle (returns only)
#   query frames   filter frames (the tracks file's frame times, data/lamaria/<seq>rsY2.txt): the first one 10 frames
#                  after the trajectory starts, then the next frame with predicted blur below MRBLUR (1.5 px; the
#                  left camera's value of out/s4_light/<seq>_frames.csv) once MRSTEP (20) frames have passed, or the
#                  frame MRSTEPMAX (30) after the last one (B1(c) of the plan: causal, the blur is known at the frame)
#   candidates     for every query, former queries at least 8 s older, within 10 m and with mean optical axes within
#                  75 deg in the PREVIOUS run's trajectory (the oracle's wider net; the filter chooses at run time with
#                  its own poses, mr.rs), nearest in axis first, at most 4
#   (TRKF=<tracks file> for the set-4 test recordings (out/s4_trk), VRS=<.vrs> for one on the external disk)
#   images         left image within 1 ms of the frame time, right image within 2 ms of the left one, from the .vrs
# Writes <out>/raw/cam{0,1}/data/<t_ns>.png, <out>/jobs.tsv (LoMa match-batch: feature a, feature b, csv), <out>/plan.json
import json
import os
import sys

import numpy as np
from PIL import Image
from projectaria_tools.core import data_provider
from projectaria_tools.core.sensor_data import TimeDomain

seq, trajf, out = sys.argv[1], sys.argv[2], os.path.abspath(sys.argv[3])
here = os.path.dirname(os.path.abspath(__file__))
H = os.path.expanduser("~")
R = os.path.abspath(here + "/../..")
STEP, STEPMAX, BLUR = int(os.environ.get("MRSTEP", 20)), int(os.environ.get("MRSTEPMAX", 30)), float(os.environ.get("MRBLUR", 1.5))
GAP, RAD, ANG, NC = 8.0, 10.0, 75.0, 4
vrs = os.environ.get("VRS", "%s/data/lamaria/dl/%s/%s.vrs" % (H, seq, seq))

ft = []
trkf = os.environ.get("TRKF", "%s/data/lamaria/%srsY2.txt" % (R, seq))
import gzip
with (gzip.open(trkf, "rt") if trkf.endswith(".gz") else open(trkf)) as h:
    for line in h:
        if line.startswith("F "):
            ft.append(float(line.split()[1]))
ft = np.array(ft)
fr = np.loadtxt("%s/out/s4_light/%s_frames.csv" % (R, seq), delimiter=",", comments="#")


def qmat(w, x, y, z):
    n = np.sqrt(w * w + x * x + y * y + z * z)
    w, x, y, z = w / n, x / n, y / n, z / n
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
                     [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
                     [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)]])


tr = np.loadtxt(trajf, usecols=range(8))
prov = data_provider.create_vrs_data_provider(vrs)
dc = prov.get_device_calibration()
T_b_d = np.linalg.inv(dc.get_transform_device_sensor("imu-right").to_matrix())
Rbc = [(T_b_d @ dc.get_camera_calib(n).get_transform_device_camera().to_matrix())[:3, :3] for n in ("camera-slam-left", "camera-slam-right")]
ez = np.array([0, 0, 1.0])
sid = [prov.get_stream_id_from_label(n) for n in ("camera-slam-left", "camera-slam-right")]
ts = [np.array(prov.get_timestamps_ns(s, TimeDomain.DEVICE_TIME), dtype=np.int64) for s in sid]


def blur(f):
    t = ft[f] * 1e9
    j = int(np.argmin(np.abs(fr[:, 0] - t)))
    return fr[j, 6] if abs(fr[j, 0] - t) < 3e7 else np.inf


def pose(f):
    j = int(np.argmin(np.abs(tr[:, 0] - ft[f])))
    if abs(tr[j, 0] - ft[f]) > 2e-3:
        return None
    Rw = qmat(*tr[j, 4:8])
    ax = Rw @ (Rbc[0] @ ez + Rbc[1] @ ez)
    return tr[j, 1:4], ax / np.linalg.norm(ax)


f0 = int(np.searchsorted(ft, tr[0, 0] - 1e-4)) + 10
q = [f0]
f = f0 + 1
while f < len(ft):
    d = f - q[-1]
    if (d >= STEP and blur(f) < BLUR) or d >= STEPMAX:
        q.append(f)
    f += 1
q = [g for g in q if pose(g) is not None]
P = {g: pose(g) for g in q}
cand = {}
for i, c in enumerate(q):
    pc, ac = P[c]
    lst = []
    for p in q[:i]:
        if ft[c] - ft[p] < GAP:
            continue
        pp, ap = P[p]
        ang = np.degrees(np.arccos(np.clip(ac @ ap, -1, 1)))
        if np.linalg.norm(pc - pp) < RAD and ang < ANG:
            lst.append((ang, p))
    lst.sort()
    cand[c] = [p for _, p in lst[:NC]]
npair = sum(len(v) for v in cand.values())
print("%s: %d frames, %d query frames (blur below %.1f px: %.0f %%), %d with candidates, %d candidate pairs" % (
    seq, len(ft), len(q), BLUR, 100 * np.mean([blur(g) < BLUR for g in q]), sum(1 for v in cand.values() if v), npair), flush=True)
used = sorted(set(q))
for c in range(2):
    os.makedirs("%s/raw/cam%d/data" % (out, c), exist_ok=True)
os.makedirs(out + "/matches", exist_ok=True)
stamps = {}
for g in used:
    tl = int(round(ft[g] * 1e9))
    il = int(np.argmin(np.abs(ts[0] - tl)))
    assert abs(int(ts[0][il]) - tl) < 1000000, (g, ts[0][il], tl)
    ir = int(np.argmin(np.abs(ts[1] - ts[0][il])))
    assert abs(int(ts[1][ir]) - int(ts[0][il])) < 2000000
    st = []
    for c, j in ((0, il), (1, ir)):
        img, meta = prov.get_image_data_by_index(sid[c], j)
        t = int(meta.capture_timestamp_ns)
        fn = "%s/raw/cam%d/data/%d.png" % (out, c, t)
        if not os.path.exists(fn):
            Image.fromarray(img.to_numpy_array()).save(fn)
        st.append(t)
    stamps[g] = st


def feat(g, c):
    return "%s/cache/cam%d/%d.loma" % (out, c, stamps[g][c])


jobs = []
for g in used:
    jobs.append((feat(g, 0), feat(g, 1), "%s/matches/s_%d.csv" % (out, g)))
for c, lst in cand.items():
    for p in lst:
        for a in range(2):
            for b in range(2):
                jobs.append((feat(p, a), feat(c, b), "%s/matches/p_%d_%d_%d%d.csv" % (out, p, c, a, b)))
with open(out + "/jobs.tsv", "w") as h:
    for j in jobs:
        h.write("\t".join(j) + "\n")
with open(out + "/plan.json", "w") as h:
    json.dump(dict(seq=seq, traj=trajf, queries=q, cand={str(k): v for k, v in cand.items()}, stamps={str(k): v for k, v in stamps.items()},
                   step=STEP, stepmax=STEPMAX, blur=BLUR), h)
print("  %d images, %d match jobs" % (2 * len(used), len(jobs)), flush=True)
