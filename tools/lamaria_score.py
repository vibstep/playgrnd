#!/usr/bin/env python3
"""lamaria_score.py <seq> <label>=<trajectory> [<label>=<trajectory> ...] [--out DIR] [--fill]

The LaMAria benchmark's own numbers for trajectories we already have, computed with the benchmark's code
(https://github.com/cvg/lamaria, unmodified checkout in $LAMARIA_SRC, default ~/vio_ref/lamaria_official/src):
  score      control-point score in % (evaluate_wrt_control_points: the surveyed tags are triangulated from their
             detections with the estimated poses and the factory camera calibration, a similarity transform to the
             surveyed coordinates is fitted, the horizontal error of each tag is mapped to 0..20 points by a piecewise
             linear function: 5 cm 20, 20 cm 18, 50 cm 15, 1 m 12, 2 m 8, 5 m 4, 10 m 0; the score is the mean / 20)
  CP@1m      share of the tags within 1 m
  R@1m R@5m  pose recall against the pseudo ground truth after that same alignment (evaluate_wrt_pgt)
  ATE        the benchmark's ATE (evo, similarity alignment to the pseudo ground truth, m): the leaderboard's number for
             the controlled set
On the leaderboard a challenge's score is the plain mean of the per-sequence scores (checked against its per-sequence
pages on 2026-11-22).

Run with the benchmark's environment (srif/score.sh does):  $LAMARIA_PY -I srif/tools/lamaria_score.py ...
Data root: $SRIF_DATA (else $VIO_DATA, else ~/data), files in <data root>/lamaria/<seq>/.
Trajectories: the estimator's output (t[s] p q(w x y z) ...), or 8 columns 't p q(x y z w)' with t in seconds or nanoseconds;
poses of the IMU (imu-right) in the world. Only this conversion is ours: time to integer nanoseconds, rows with
non-finite values and rows farther than 1 ms from an image of the recording are left out (the benchmark's loader would
stop on them), duplicates removed.
--fill: a pose for every image of the recording between the first and the last estimate (position linear, attitude
slerp between the two neighbouring estimates, gaps up to 0.25 s). The pose recall counts every keyframe of the pseudo
ground truth, and those lie on the 20 Hz image grid: a 10 Hz trajectory cannot exceed about 50 % without this.
Needs <data>/<seq>/{control_points.json (ground_truth/sparse/<seq>.json of the benchmark), aria_calibration.json, pgt.txt}.
"""
import json
import math
import os
import re
import subprocess
import sys
import tempfile

SRC = os.environ.get("LAMARIA_SRC", os.path.expanduser("~/vio_ref/lamaria_official/src"))
DATA = os.path.join(os.environ.get("SRIF_DATA") or os.environ.get("VIO_DATA") or os.path.expanduser("~/data"), "lamaria")


def slerp(q0, q1, a):
    d = sum(x * y for x, y in zip(q0, q1))
    if d < 0:
        q1, d = [-x for x in q1], -d
    if d > 0.9995:
        q = [x + a * (y - x) for x, y in zip(q0, q1)]
    else:
        th = math.acos(d)
        s0, s1 = math.sin((1 - a) * th) / math.sin(th), math.sin(a * th) / math.sin(th)
        q = [s0 * x + s1 * y for x, y in zip(q0, q1)]
    nrm = math.sqrt(sum(x * x for x in q))
    return [x / nrm for x in q]


def fill(dst, stamps):
    """rewrite dst with a pose at every image time between its first and last row -> rows written"""
    import bisect
    rows = sorted([int(p[0])] + [float(x) for x in p[1:]] for p in (ln.split() for ln in open(dst)))
    n = 0
    with open(dst, "w") as g:
        for k in range(len(rows)):
            r = rows[k]
            g.write(f"{r[0]} {r[1]:.9f} {r[2]:.9f} {r[3]:.9f} {r[4]:.10f} {r[5]:.10f} {r[6]:.10f} {r[7]:.10f}\n")
            n += 1
            if k + 1 == len(rows) or rows[k + 1][0] - r[0] > 0.25e9:
                continue
            r1 = rows[k + 1]
            for t in stamps[bisect.bisect_left(stamps, r[0] + 1000001):bisect.bisect_left(stamps, r1[0] - 1000000)]:
                a = (t - r[0]) / (r1[0] - r[0])
                p = [r[i] + a * (r1[i] - r[i]) for i in (1, 2, 3)]
                q = slerp(r[4:], r1[4:], a)
                g.write(f"{t} {p[0]:.9f} {p[1]:.9f} {p[2]:.9f} {q[0]:.10f} {q[1]:.10f} {q[2]:.10f} {q[3]:.10f}\n")
                n += 1
    return n


def convert(src, dst, stamps):
    """-> (rows written, rows left out)"""
    import bisect
    n = bad = 0
    seen = set()
    with open(src) as f, open(dst, "w") as g:
        for ln in f:
            p = ln.split()
            if len(p) < 8 or p[0][0] == "#":
                continue
            try:
                v = [float(x) for x in p[1:8]]
            except ValueError:
                continue
            if "." in p[0] and float(p[0]) < 1e7:  # seconds
                a, b = p[0].split(".")
                t = int(a) * 10**9 + int((b + "000000000")[:9])
            else:
                t = int(round(float(p[0])))
            q = v[3:]
            if len(p) > 8:  # fast.cpp: quaternion w x y z
                q = [q[1], q[2], q[3], q[0]]
            if not all(math.isfinite(x) for x in v) or abs(sum(x * x for x in q) - 1) > 1e-3 or max(abs(x) for x in v[:3]) > 1e7:
                bad += 1
                continue
            i = bisect.bisect_left(stamps, t)
            d = min(abs(stamps[j] - t) for j in (i - 1, i) if 0 <= j < len(stamps))
            if d > 1e6 or t in seen:
                bad += 1
                continue
            seen.add(t)
            g.write(f"{t} {v[0]:.9f} {v[1]:.9f} {v[2]:.9f} {q[0]:.10f} {q[1]:.10f} {q[2]:.10f} {q[3]:.10f}\n")
            n += 1
    return n, bad


def official(mod, args):
    r = subprocess.run([sys.executable, "-m", mod] + args, cwd=SRC, capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def num(pat, txt):
    m = re.search(pat, txt)
    return float(m.group(1)) if m else float("nan")


def main():
    a = [x for x in sys.argv[1:] if not x.startswith("--")]
    seq, items = a[0], a[1:]
    out = sys.argv[sys.argv.index("--out") + 1] if "--out" in sys.argv else tempfile.mkdtemp(prefix="lamscore_")
    if "--out" in sys.argv:
        items = [x for x in items if x != out]
    out = os.path.abspath(out)  # (the benchmark's scripts run from their own directory)
    os.makedirs(out, exist_ok=True)
    cp =f"{DATA}/{seq}/control_points.json"
    cal = f"{DATA}/{seq}/aria_calibration.json"
    pgt = f"{DATA}/{seq}/pgt.txt"
    stamps = sorted(int(k) for k in json.load(open(cp))["timestamps"]["camera-slam-left"])
    print(f"# {seq}: {len(json.load(open(cp))['control_points'])} control points, {len(stamps)} images, results in {out}")
    print(f"# {'label':<28} {'score %':>8} {'CP@1m %':>8} {'R@1m %':>7} {'R@5m %':>7} {'ATE m':>8} {'poses':>6} {'left out':>8}")
    for it in items:
        label, src = it.split("=", 1)
        d = f"{out}/{seq}_{label}"
        os.makedirs(d, exist_ok=True)
        est = f"{d}/estimate.txt"
        n, bad = convert(src, est, stamps)
        if "--fill" in sys.argv:
            n = fill(est, stamps)
        rc, log = official("evaluate_wrt_control_points", ["--estimate", est, "--cp_json_file", cp, "--device_calibration_json", cal,
                                                           "--corresponding_sensor", "imu", "--output_path", d])
        score, rec = num(r"CP Score: ([-0-9.]+)", log), num(r"CP Recall @ 1m: ([-0-9.]+)", log)
        r1 = r5 = float("nan")
        if rc == 0:
            rc2, log2 = official("evaluate_wrt_pgt", ["--estimate", est, "--gt_estimate", pgt, "--sparse_eval_result", f"{d}/sparse_eval_result.npy"])
            r1, r5 = num(r"Pose Recall @ 1.0m: ([-0-9.]+)", log2), num(r"Pose Recall @ 5.0m: ([-0-9.]+)", log2)
            log += log2
        rc3, log3 = official("evaluate_wrt_mps", ["--estimate", est, "--gt_estimate", pgt])
        ate = num(r"ATE RMSE: ([-0-9.]+)", log3)
        open(f"{d}/official.log", "w").write(log + log3)
        print(f"  {label:<28} {score:8.1f} {rec:8.1f} {r1:7.1f} {r5:7.1f} {ate:8.3f} {n:6d} {bad:8d}" + ("" if rc == 0 else "   (control-point evaluation failed: see official.log)"), flush=True)


if __name__ == "__main__":
    main()
