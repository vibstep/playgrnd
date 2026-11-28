//! `srif-eval rpe`: the port of tools/rpetime.py. Relative pose error over consecutive windows as a function of
//! time. Per window: ground-truth displacement length, error of the relative translation (m, body frame of the window
//! start), ratio of estimated to true displacement length, error of the relative rotation (deg).
//! `--summary`: one line per run instead of the table: mean relative translation error per window (m and % of the
//! distance), RMS of (length ratio - 1) in %, mean rotation error (deg); windows with less than 2 m of motion, and
//! those starting in the first second, are left out of the summary.
//! Ground truth: LaMAria pgt.txt (t[ns] p qxyzw) or any 't p qxyzw'; runs: estimator output (t p qwxyz ...) or
//! 't p qxyzw' (8 columns). As in the Python tool, times are taken as nanoseconds when the first one exceeds 1e9.
//!
//! `--interp` (not in the Python tool; without it the output is that of the Python tool): for a ground truth that
//! exists only at some times (LaMAria recordings with control points: keyframes, gaps up to about 1 s) and a
//! trajectory sampled at other times. The windows are made of ground-truth samples: the end is the sample nearest to
//! start + window, and it must be within 0.3 s of that time; the start is, among the samples within half a step of
//! the nominal start (first common time + k * step) that have such an end, the one nearest to the nominal start
//! (no window when there is none). The estimate is interpolated at those two times (position linear, attitude
//! slerp); a time whose two neighbouring estimates are more than 0.25 s apart has no estimate (an estimate within
//! 1 us of the time is taken as it is), and the window is then left out for that trajectory (nan in the table).
//! Everything else is as without the option: the error is normalised by the ground-truth displacement between the
//! two samples actually used, so that a window of 4.8 or 5.3 s counts with its own length; the time printed is that
//! of the start sample. With a ground truth at every time of the estimates the result is that of the default.
//!
//! `--snap` (with `--interp`): interpolating a 10 Hz estimate of a head-worn device is not harmless. The attitude
//! between two estimates 0.1 s apart is off by some tenths of a degree, and the attitude at the window start turns
//! the whole relative translation: on the dense ground truth of LaMAria R_04 thinned to keyframes, 0.49 % and
//! 0.095 deg become 0.86 % and 0.74 deg. With `--snap` only the ground-truth samples at whose time every trajectory
//! has an estimate (within 1 us) are used, so that nothing is interpolated (the same thinned ground truth then
//! gives 0.49 % and 0.094 deg); the windows are made of those samples as described above.

use crate::np::{self, ff, fw, M3, V3};

struct Traj {
    t: Vec<f64>,
    p: Vec<V3>,
    q: Vec<[f64; 4]>, // x y z w
}

fn load(file: &str, gt: bool) -> Result<Traj, String> {
    // the delimiter is chosen from the second line of the file
    let text = np::read_text(file)?;
    let comma = match text.lines().nth(1) {
        Some(l) => l.contains(','),
        None => return Err("IndexError: list index out of range".into()),
    };
    drop(text);
    let a = np::loadtxt(file, comma)?;
    if !a.two_dim() {
        return Err("IndexError: too many indices for array: array is 1-dimensional, but 2 were indexed".into());
    }
    if a.cols < 8 {
        return Err(format!("IndexError: {file}: {} columns, expected t p q (8 or more)", a.cols));
    }
    let k = if a.at(0, 0) > 1e9 { 1e-9 } else { 1.0 };
    let qi = if gt || a.cols == 8 { [4, 5, 6, 7] } else { [5, 6, 7, 4] };
    Ok(Traj {
        t: (0..a.rows).map(|i| a.at(i, 0) * k).collect(),
        p: (0..a.rows).map(|i| [a.at(i, 1), a.at(i, 2), a.at(i, 3)]).collect(),
        q: (0..a.rows).map(|i| [a.at(i, qi[0]), a.at(i, qi[1]), a.at(i, qi[2]), a.at(i, qi[3])]).collect(),
    })
}

/// Rotation matrix of a quaternion x y z w (normalized first).
fn q_r(q: [f64; 4]) -> M3 {
    let n = np::norm(&q);
    let (x, y, z, w) = (q[0] / n, q[1] / n, q[2] / n, q[3] / n);
    [
        [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - z * w), 2.0 * (x * z + y * w)],
        [2.0 * (x * y + z * w), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - x * w)],
        [2.0 * (x * z - y * w), 2.0 * (y * z + x * w), 1.0 - 2.0 * (x * x + y * y)],
    ]
}

/// The sample nearest in time (numpy `argmin(abs(T - t))`: the first minimum, or the first NaN).
fn nearest(t: f64, tr: &Traj) -> usize {
    let (mut best, mut bi) = (f64::INFINITY, 0);
    for (i, &ti) in tr.t.iter().enumerate() {
        let d = (ti - t).abs();
        if d.is_nan() {
            bi = i;
            break;
        }
        if d < best {
            best = d;
            bi = i;
        }
    }
    bi
}

/// The pose of the sample nearest in time.
fn pose(t: f64, tr: &Traj) -> (V3, M3) {
    let bi = nearest(t, tr);
    (tr.p[bi], q_r(tr.q[bi]))
}

/// `--interp`: largest distance in time of the two estimates around a ground-truth time (s).
const INTERP_MAX_GAP: f64 = 0.25;
/// `--interp`: an estimate this close to the ground-truth time is used without interpolation (s).
const INTERP_SAME: f64 = 1e-6;
/// `--interp`: largest distance of the ground-truth sample ending a window from start + window (s).
const INTERP_END_TOL: f64 = 0.3;

/// Spherical interpolation of two quaternions (x y z w, any norm) along the shorter arc; the result has unit norm.
fn slerp(q0: [f64; 4], q1: [f64; 4], a: f64) -> [f64; 4] {
    let (n0, n1) = (np::norm(&q0), np::norm(&q1));
    let u = q0.map(|v| v / n0);
    let mut v = q1.map(|v| v / n1);
    let mut d: f64 = (0..4).map(|k| u[k] * v[k]).sum();
    if d < 0.0 {
        v = v.map(|x| -x);
        d = -d;
    }
    let th = d.min(1.0).acos();
    let s = th.sin();
    // nearly equal attitudes: linear interpolation, normalised below
    let (c0, c1) = if s < 1e-9 { (1.0 - a, a) } else { (((1.0 - a) * th).sin() / s, (a * th).sin() / s) };
    let q = [c0 * u[0] + c1 * v[0], c0 * u[1] + c1 * v[1], c0 * u[2] + c1 * v[2], c0 * u[3] + c1 * v[3]];
    let n = np::norm(&q);
    q.map(|x| x / n)
}

/// `--snap`: the ground-truth samples at whose time every run has an estimate (within INTERP_SAME).
fn coincident(g: &Traj, runs: &[Traj]) -> Vec<bool> {
    let has = |r: &Traj, t: f64| {
        let j = r.t.partition_point(|&v| v < t);
        (j < r.t.len() && r.t[j] - t <= INTERP_SAME) || (j > 0 && t - r.t[j - 1] <= INTERP_SAME)
    };
    g.t.iter().map(|&t| runs.iter().all(|r| has(r, t))).collect()
}

/// `--interp`: the pose of a trajectory (times increasing) at the time t; None outside the trajectory and where its
/// two samples around t are more than INTERP_MAX_GAP apart.
fn pose_at(t: f64, tr: &Traj) -> Option<(V3, M3)> {
    let n = tr.t.len();
    let j = tr.t.partition_point(|&v| v < t); // the first sample not before t
    if j < n && tr.t[j] - t <= INTERP_SAME {
        return Some((tr.p[j], q_r(tr.q[j])));
    }
    if j > 0 && t - tr.t[j - 1] <= INTERP_SAME {
        return Some((tr.p[j - 1], q_r(tr.q[j - 1])));
    }
    if j == 0 || j == n {
        return None;
    }
    let gap = tr.t[j] - tr.t[j - 1];
    if !(gap <= INTERP_MAX_GAP) {
        return None;
    }
    let a = (t - tr.t[j - 1]) / gap;
    let (p0, p1) = (tr.p[j - 1], tr.p[j]);
    let p = [p0[0] + a * (p1[0] - p0[0]), p0[1] + a * (p1[1] - p0[1]), p0[2] + a * (p1[2] - p0[2])];
    Some((p, q_r(slerp(tr.q[j - 1], tr.q[j], a))))
}

/// Python's `max(a, b)` / `min(a, b)` of two floats (the first one unless the second is larger / smaller).
fn py_max(a: f64, b: f64) -> f64 {
    if b > a {
        b
    } else {
        a
    }
}
fn py_min(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

/// Python's `float(text)`, close enough for a window length.
fn py_float(s: &str) -> Result<f64, String> {
    s.trim().parse::<f64>().map_err(|_| format!("ValueError: could not convert string to float: '{s}'"))
}

pub const USAGE: &str = "srif-eval rpe <pgt.txt | gt 't x y z qx qy qz qw'> <window s> <step s> <trajectory> [<trajectory> ...] [--summary] [--interp [--snap]]";

/// `argv`: the arguments after `rpe`.
pub fn run(argv: &[String], out: &mut dyn std::io::Write) -> Result<(), String> {
    if argv.len() < 4 {
        return Err(format!("usage: {USAGE}"));
    }
    let mut g = load(&argv[0], true)?;
    let (win, step) = (py_float(&argv[1])?, py_float(&argv[2])?);
    let summary = argv.iter().any(|a| a == "--summary");
    let interp = argv.iter().any(|a| a == "--interp");
    let snap = interp && argv.iter().any(|a| a == "--snap");
    let files: Vec<&String> = argv[3..].iter().filter(|a| !["--summary", "--interp", "--snap"].contains(&a.as_str())).collect();
    if files.is_empty() {
        return Err("ValueError: max() iterable argument is empty".into());
    }
    let runs: Vec<Traj> = files.iter().map(|f| load(f, false)).collect::<Result<_, _>>()?;
    if snap {
        let same = coincident(&g, &runs);
        let keep = |i: &usize| same[*i];
        g = Traj {
            t: (0..g.t.len()).filter(keep).map(|i| g.t[i]).collect(),
            p: (0..g.t.len()).filter(keep).map(|i| g.p[i]).collect(),
            q: (0..g.t.len()).filter(keep).map(|i| g.q[i]).collect(),
        };
        if g.t.len() < 2 {
            return Err(format!("ValueError: --snap: {} ground-truth samples at the times of the estimates", g.t.len()));
        }
    }
    let mut acc: Vec<Vec<[f64; 4]>> = runs.iter().map(|_| Vec::new()).collect();
    let first = runs.iter().map(|r| r.t[0]).reduce(py_max).unwrap();
    let last = runs.iter().map(|r| *r.t.last().unwrap()).reduce(py_min).unwrap();
    let t0 = py_max(g.t[0], first);
    let t1 = py_min(*g.t.last().unwrap(), last);
    if !summary {
        let names: Vec<String> = files
            .iter()
            .map(|f| {
                let b: Vec<char> = np::basename(f).chars().collect();
                let tail: String = b[b.len().saturating_sub(24)..].iter().collect();
                format!("{tail:>28}")
            })
            .collect();
        let _ = writeln!(out, "  t(s)  gt-len  {}   (err m, len ratio, rot deg)", names.join("  "));
    }
    let mut t = t0;
    while t + win <= t1 {
        // the Python tool never ends with a step that does not advance the time
        if step < 0.0 || t + step == t {
            let _ = out.flush();
            return Err(format!("ValueError: step {step} does not advance the window"));
        }
        // the two ground-truth samples of the window, and the times at which the estimates are taken
        let (ia, ib) = if interp {
            // (distance of the start from the nominal start, start, end)
            let mut best: Option<(f64, usize, usize)> = None;
            for (i, &ti) in g.t.iter().enumerate() {
                let d = ti - t;
                if !(d > -0.5 * step && d <= 0.5 * step) || best.is_some_and(|b| d.abs() >= b.0) {
                    continue;
                }
                let ie = nearest(ti + win, &g);
                if ie > i && (g.t[ie] - (ti + win)).abs() <= INTERP_END_TOL {
                    best = Some((d.abs(), i, ie));
                }
            }
            match best {
                Some((_, ia, ib)) => (ia, ib),
                None => {
                    t += step;
                    continue;
                }
            }
        } else {
            (nearest(t, &g), nearest(t + win, &g))
        };
        let (pa, ra) = (g.p[ia], q_r(g.q[ia]));
        let (pb, rb) = (g.p[ib], q_r(g.q[ib]));
        let dg = np::mtv(&ra, np::sub(pb, pa));
        let rg = np::mtm(&ra, &rb);
        let ndg = np::norm(&dg);
        let mut line = format!("{} {}  ", fw(if interp { g.t[ia] - t0 } else { t - t0 }, 6, 1), fw(ndg, 6, 2));
        for (kr, r) in runs.iter().enumerate() {
            let ((xa, sa), (xb, sb)) = if interp {
                match (pose_at(g.t[ia], r), pose_at(g.t[ib], r)) {
                    (Some(a), Some(b)) => (a, b),
                    _ => {
                        line += &format!("  {} {} {}      ", fw(f64::NAN, 6, 3), fw(f64::NAN, 6, 3), fw(f64::NAN, 5, 2));
                        continue;
                    }
                }
            } else {
                (pose(t, r), pose(t + win, r))
            };
            let de = np::mtv(&sa, np::sub(xb, xa));
            let re = np::mtm(&sa, &sb);
            // trace(Rg.T @ Re)
            let d = |i: usize| np::dot3f([rg[0][i], rg[1][i], rg[2][i]], [re[0][i], re[1][i], re[2][i]]);
            let tr = (d(0) + d(1)) + d(2);
            let ang = ((tr - 1.0) / 2.0).clamp(-1.0, 1.0).acos().to_degrees();
            let (err, nde) = (np::norm(&np::sub(de, dg)), np::norm(&de));
            let den = if 1e-9 > ndg { 1e-9 } else { ndg };
            line += &format!("  {} {} {}      ", fw(err, 6, 3), fw(nde / den, 6, 3), fw(ang, 5, 2));
            if ndg >= 2.0 && t - t0 >= 1.0 {
                acc[kr].push([err, ndg, nde / ndg - 1.0, ang]);
            }
        }
        if !summary {
            let _ = writeln!(out, "{line}");
        }
        t += step;
    }
    if summary {
        for (f, a) in files.iter().zip(&acc) {
            let name = np::basename(f);
            if a.is_empty() || a.iter().any(|r| r.iter().any(|v| !v.is_finite())) {
                let _ = writeln!(out, "{name}: rpe {}s nan", ff(win, 0));
                continue;
            }
            let col = |k: usize| -> Vec<f64> { a.iter().map(|r| r[k]).collect() };
            let (e, l, a3) = (col(0), col(1), col(3));
            let s2: Vec<f64> = a.iter().map(|r| r[2] * r[2]).collect();
            let _ = writeln!(
                out,
                "{name}: rpe {}s {} m ({} %) | scale rms {} % | rot {} deg | windows {}",
                ff(win, 0),
                ff(np::pairwise_mean(&e), 3),
                ff(100.0 * np::pairwise_sum(&e) / np::pairwise_sum(&l), 2),
                ff(100.0 * np::pairwise_mean(&s2).sqrt(), 2),
                ff(np::pairwise_mean(&a3), 3),
                a.len()
            );
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn traj(t: &[f64], x: &[f64], yaw: &[f64]) -> Traj {
        Traj {
            t: t.to_vec(),
            p: x.iter().map(|&x| [x, 0.0, 0.0]).collect(),
            q: yaw.iter().map(|&a: &f64| [0.0, 0.0, (a / 2.0).sin(), (a / 2.0).cos()]).collect(),
        }
    }

    #[test]
    fn interpolation_between_samples() {
        // the third sample has the opposite quaternion sign, the fourth comes after a gap
        let mut tr = traj(&[0.0, 0.1, 0.2, 0.6], &[0.0, 1.0, 2.0, 6.0], &[0.0, 0.2, 0.4, 1.2]);
        tr.q[2] = tr.q[2].map(|v| -v);
        let (p, r) = pose_at(0.15, &tr).unwrap();
        assert!((p[0] - 1.5).abs() < 1e-12);
        let e = q_r([0.0, 0.0, 0.15f64.sin(), 0.15f64.cos()]);
        for i in 0..3 {
            for j in 0..3 {
                assert!((r[i][j] - e[i][j]).abs() < 1e-12);
            }
        }
        assert!(pose_at(0.4, &tr).is_none()); // neighbours 0.4 s apart
        assert!(pose_at(-0.01, &tr).is_none() && pose_at(0.61, &tr).is_none());
        assert_eq!(pose_at(0.6 - 1e-9, &tr).unwrap().0[0], 6.0); // the sample itself, although it follows a gap
        assert_eq!(pose_at(0.1, &tr).unwrap().0[0], 1.0);
    }

    #[test]
    fn samples_with_an_estimate() {
        let z = [0.0; 5];
        let g = traj(&[0.0, 0.05, 0.2, 0.25, 1.0], &z, &z);
        let r = traj(&[0.0, 0.2 + 1e-8, 0.7], &z[..3], &z[..3]);
        assert_eq!(coincident(&g, &[r]), [true, false, true, false, false]);
    }

    #[test]
    fn slerp_ends_and_equal_attitudes() {
        let (a, b) = ([0.0, 0.0, 0.0, 2.0], [0.0, 0.6, 0.0, 0.8]);
        assert_eq!(slerp(a, b, 0.0), [0.0, 0.0, 0.0, 1.0]);
        let q = slerp(a, b, 1.0);
        assert!((q[1] - 0.6).abs() < 1e-15 && (q[3] - 0.8).abs() < 1e-15);
        let q = slerp(b, b, 0.3);
        assert!((0..4).all(|k| (q[k] - b[k]).abs() < 1e-15));
    }
}
