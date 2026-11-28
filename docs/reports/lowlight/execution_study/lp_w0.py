# lp_w0.py <seq> <tag> : step W0 of report/low_light_plan.md. Does the alignment's gradient matrix predict the error of
# the photometric observations the filter keeps?
#  inputs  out/jobs/lp_logs/<seq>_<tag>.alog (LPALOG of srif-mr, photo/lplog.rs) and .plslog (PLSLOG: residual of every
#          observation the newest frame ends with, after its solve and gate), both every 5th frame; frame times from
#          the tracks file (lp_logs/<seq>_ftimes.txt), gain from out/s4_light/<seq>_frames.csv
#  join    (frame, point, camera); accepted alignments only, keys with more than one accepted alignment dropped;
#          photometric kind (1, 2), observer not the host frame, pixel agreement < 0.01 px
#  model   Sigma_raw = s0^2 I + k h^-1 (raw pixels), k = 2 s^2 with s the image noise from the gain (5 at gain 15, as
#          sqrt(gain / 15); report/lowlight/nightfix_study/nt_status.txt) [model G], or k = n rms^2 / (n - 4) of the
#          alignment itself [model R]; mapped to the estimator coordinates of the residual by J (Sigma = J S J')
#  test    along each eigen-direction of Sigma: predicted sigma, the residual projected; classes of predicted sigma
#          (deciles); robust residual sigma (1.4826 MAD) per class; slope of residual against predicted sigma (least
#          squares on the class variances: resid^2 = a^2 + b^2 pred^2, a the floor s0, b the slope; proceed if b is
#          within 0.7-1.3 at night); also the residual sigma of all observations (the scalar weight: 0.3 px)
import os
import sys

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
seq, tag = sys.argv[1], sys.argv[2]
base = "%s/lp_logs/%s_%s" % (here, seq, tag)
A = np.fromfile(base + ".alog", dtype="<f4").reshape(-1, 20)
P = np.fromfile(base + ".plslog", dtype="<f4").reshape(-1, 20)
ft = np.loadtxt("%s/lp_logs/%s_ftimes.txt" % (here, seq))
fr = np.loadtxt("%s/../s4_light/%s_frames.csv" % (here, seq), delimiter=",", comments="#")
print("%s %s: %d alignment records, %d PLSLOG records" % (seq, tag, len(A), len(P)))

# gain per filter frame (camera 0 / 1 columns 2 / 4), blur (column 6)
tns = fr[:, 0]


def frame_rows(fids):
    t = ft[np.clip(fids.astype(int), 0, len(ft) - 1)] * 1e9
    j = np.clip(np.searchsorted(tns, t), 1, len(tns) - 1)
    j = np.where(np.abs(tns[j - 1] - t) < np.abs(tns[j] - t), j - 1, j)
    return j


# accepted alignments, unique keys
acc = A[A[:, 5] == 0]
key = (acc[:, 0].astype(np.int64) * 10_000_000 + acc[:, 1].astype(np.int64)) * 8 + acc[:, 2].astype(np.int64)
u, inv, cnt = np.unique(key, return_inverse=True, return_counts=True)
ok1 = cnt[inv] == 1
acc, key = acc[ok1], key[ok1]
print("  accepted %d, unique keys %d (dropped %d with several accepted alignments)" % ((A[:, 5] == 0).sum(), len(acc), (~ok1).sum()))
kind = P[:, 3].astype(int)
flags = P[:, 15].astype(int)
sel = ((kind == 1) | (kind == 2)) & ((flags & 8) == 0)
Pp = P[sel]
pkey = (Pp[:, 0].astype(np.int64) * 10_000_000 + Pp[:, 1].astype(np.int64)) * 8 + Pp[:, 2].astype(np.int64)
order = np.argsort(key)
ks = key[order]
pos = np.searchsorted(ks, pkey)
pos = np.clip(pos, 0, len(ks) - 1)
hit = ks[pos] == pkey
Pp, ai = Pp[hit], order[pos[hit]]
Aa = acc[ai]
dpx = np.hypot(Pp[:, 4] - Aa[:, 12], Pp[:, 5] - Aa[:, 13])
good = (dpx < 0.01) & np.all(np.isfinite(Aa[:, 16:20]), axis=1)
print("  photometric observations of non-host frames in PLSLOG %d, joined %d, pixel agreement < 0.01 px %d (median offset %.2g px)" % (
    sel.sum(), hit.sum(), good.sum(), np.median(dpx) if len(dpx) else np.nan))
Pp, Aa = Pp[good], Aa[good]
r = Pp[:, 12:14].astype(float)               # residual, estimator coordinates (px)
h = np.stack([np.stack([Aa[:, 9], Aa[:, 10]], 1), np.stack([Aa[:, 10], Aa[:, 11]], 1)], 1).astype(float)
# to_est gives estimator units (SIGPX = 0.3 px each, cam.rs); PLSLOG residuals are in px (x px_z = 0.3 fx / focal)
J = 0.3 * Aa[:, 16:20].reshape(-1, 2, 2).astype(float)
rms = Aa[:, 8].astype(float)
cam = Aa[:, 2].astype(int)
rows = frame_rows(Aa[:, 0])
gain = np.where(cam == 0, fr[rows, 2], fr[rows, 4])
blur = fr[rows, 6]
print("  gain median %.1f (p10 %.1f, p90 %.1f), blur median %.2f px; |r| median %.3f px; rms median %.2f; J: |J - I| median %.3f" % (
    np.median(gain), np.percentile(gain, 10), np.percentile(gain, 90), np.nanmedian(blur), np.median(np.hypot(r[:, 0], r[:, 1])),
    np.median(rms), np.median(np.linalg.norm(J - np.eye(2), axis=(1, 2)))))
# h is singular for an edge (floor subtracted): pseudo-inverse with a cap at 10 px sigma
det_ok = np.ones(len(h), bool)


def hinv(hh):
    w, v = np.linalg.eigh(hh)
    w = np.maximum(w, 1e-12)
    return np.einsum("nij,nj,nkj->nik", v, 1 / w, v)


Hi = hinv(h)


def rsig(x):
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(np.abs(x - np.median(x))) if len(x) > 10 else np.nan


def test(k, label):
    """classes (deciles) of the predicted sigma along the eigen-directions of J k h^-1 J'; fit of the class
    variances: resid^2 = a^2 + b^2 pred^2 (a: floor of what the gradient matrix does not predict, b: the slope)"""
    S = k[:, None, None] * Hi
    S = np.einsum("nij,njk,nlk->nil", J, S, J)
    w, v = np.linalg.eigh(S)
    ps = np.sqrt(np.maximum(w, 0)).reshape(-1)
    pr = np.einsum("nij,ni->nj", v, r).reshape(-1)
    fin = np.isfinite(ps) & (ps < 10)
    ps, pr = ps[fin], pr[fin]
    qs = np.quantile(ps, np.linspace(0, 1, 11))
    pts = []
    for lo, hi in zip(qs[:-1], qs[1:]):
        m = (ps >= lo) & (ps <= hi)
        pts.append((np.median(ps[m]), rsig(pr[m]), m.sum()))
    pts = np.array(pts)
    A_ = np.stack([np.ones(len(pts)), pts[:, 0] ** 2], 1)
    sol, *_ = np.linalg.lstsq(A_, pts[:, 1] ** 2, rcond=None)
    a2, b2 = sol
    a, b = np.sqrt(max(a2, 0)), np.sqrt(max(b2, 0))
    fit = np.sqrt(np.maximum(a2 + b2 * pts[:, 0] ** 2, 1e-12))
    dev = np.max(np.abs(pts[:, 1] / fit - 1))
    print("    %s: slope b %.2f, floor a %.3f px, largest class deviation from the fit %.0f %% | classes (predicted -> residual sigma, px):" % (label, b, a, 100 * dev))
    print("      " + "  ".join("%.3f->%.3f" % (p, q) for p, q, _ in pts))
    z = pr / np.sqrt(a2 + b2 * ps ** 2)
    print("      whitened by the fit (a, b): sigma %.2f overall; by class %s" % (rsig(z), " ".join("%.2f" % rsig(z[(ps >= lo) & (ps <= hi)]) for lo, hi in zip(qs[:-1], qs[1:]))))
    return b, a, dev


night = np.nanmedian(gain) >= 8
for label, sel_g in (("all", np.ones(len(gain), bool)), ("gain >= 8", gain >= 8), ("gain < 8", gain < 8)):
    if sel_g.sum() < 1000:
        continue
    print("  observations %s: %d" % (label, sel_g.sum()))
    sub = lambda x: x[sel_g]
    s_gain = 5.0 * np.sqrt(np.maximum(sub(gain), 0) / 15.0)
    kG = 2 * s_gain ** 2
    kR = 25 * sub(rms) ** 2 / 21
    global_r, global_J, global_Hi = r, J, Hi
    r, J, Hi = sub(global_r), sub(global_J), sub(global_Hi)
    for mlab, k in (("model G (noise from gain)", kG), ("model R (rms of the alignment)", kR)):
        test(k, mlab)
    r, J, Hi = global_r, global_J, global_Hi
    print("    residual sigma per axis of all these observations (the scalar weight treats them alike): %.3f px" % rsig(np.concatenate([sub(r)[:, 0], sub(r)[:, 1]])))
