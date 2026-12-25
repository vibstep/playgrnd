//! `srif-eval fpv`: the relative error of the UZH-FPV leader board (https://fpv.ifi.uzh.ch/uzh/uzh-fpv-leader-board/),
//! computed as rpg_trajectory_evaluation does (https://github.com/uzh-rpg/rpg_trajectory_evaluation,
//! `compute_relative_error` with its `compute_comparison_indices_length`; checked against that code, see
//! docs/reports/uzhfpv.md).
//!
//! For each sub-trajectory length L (40, 60, 80, 100, 120 m): every matched pose i is a start; its end j is the
//! pose whose ground-truth path length from the start of the trajectory is nearest to that of i plus L (within
//! 0.2 L). The estimated relative pose T_i^-1 T_j is compared with the true one: the error is the norm of the
//! difference of the two relative translations (each in its own start frame) in % of L, and the angle of the
//! relative rotation error in degrees per metre. The leader board ranks by the mean translation error over all
//! samples of all lengths; the mean rotation error is the second number.
//!
//! Matching of estimate and ground truth as the toolbox: by time stamp, nearest first, at most 0.02 s apart
//! (--interp: the ground truth interpolated at the estimate's stamps instead: position linear, rotation spherical).
//! Path lengths are those of the matched ground-truth positions, as in the toolbox.
//!
//! `--pairs`: the arguments are (ground truth, trajectory) pairs of several sequences; a last line gives the mean over
//! the samples of all of them, which is how the leader board's overall figure pools its sequences.
//!
//!   ground truth  "t tx ty tz qx qy qz qw" per line (the dataset's groundtruth.txt; pose of the IMU in the world)
//!   trajectory    the estimator's lines "t p(3) q(w x y z) ..." (--xyzw: "t tx ty tz qx qy qz qw", the leader
//!                 board's submission format)

use nalgebra::{Matrix3, Quaternion, UnitQuaternion, Vector3};

pub const USAGE: &str = "srif-eval fpv <groundtruth.txt> <trajectory> [<trajectory> ...] [--lens 40,60,80,100,120] [--xyzw] [--interp] [--detail] [--dump <file>]\n       srif-eval fpv --pairs <groundtruth.txt> <trajectory> [<groundtruth.txt> <trajectory> ...] [...]  (several sequences, and the mean over all their samples)";

type V = Vector3<f64>;
type R = Matrix3<f64>;

pub struct Poses {
    t: Vec<f64>,
    p: Vec<V>,
    q: Vec<UnitQuaternion<f64>>,
}

/// lines of numbers (blank or comma separated; '#' lines skipped); `wfirst`: the quaternion is (w x y z) in columns
/// 4..8, else (x y z w)
fn load(path: &str, wfirst: bool) -> Result<Poses, String> {
    let txt = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let mut o = Poses { t: Vec::new(), p: Vec::new(), q: Vec::new() };
    for l in txt.lines() {
        let l = l.trim();
        if l.is_empty() || l.starts_with('#') {
            continue;
        }
        let v: Vec<f64> = l.split(|c: char| c == ',' || c.is_whitespace()).filter(|s| !s.is_empty()).take(8).map(|s| s.parse::<f64>().unwrap_or(f64::NAN)).collect();
        if v.len() < 8 || v.iter().any(|x| !x.is_finite()) {
            continue;
        }
        let (w, x, y, z) = if wfirst { (v[4], v[5], v[6], v[7]) } else { (v[7], v[4], v[5], v[6]) };
        if !(w * w + x * x + y * y + z * z > 1e-12) {
            continue;
        }
        o.t.push(v[0]);
        o.p.push(V::new(v[1], v[2], v[3]));
        o.q.push(UnitQuaternion::from_quaternion(Quaternion::new(w, x, y, z)));
    }
    if o.t.len() < 2 {
        return Err(format!("{path}: fewer than two poses (lines of 8 numbers)"));
    }
    Ok(o)
}

/// `associate` of the toolbox (associate_timestamps.py): all pairs closer than `max_diff`, the closest first, each
/// stamp used once; returns (estimate index, ground-truth index) in order
fn associate(te: &[f64], tg: &[f64], max_diff: f64) -> Vec<(usize, usize)> {
    let mut cand: Vec<(f64, usize, usize)> = Vec::new();
    for (i, &a) in te.iter().enumerate() {
        let lo = tg.partition_point(|&b| b <= a - max_diff);
        let hi = tg.partition_point(|&b| b < a + max_diff);
        for j in lo..hi {
            let d = (a - tg[j]).abs();
            if d < max_diff {
                cand.push((d, i, j));
            }
        }
    }
    cand.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let (mut ue, mut ug) = (vec![false; te.len()], vec![false; tg.len()]);
    let mut m = Vec::new();
    for (_, i, j) in cand {
        if !ue[i] && !ug[j] {
            ue[i] = true;
            ug[j] = true;
            m.push((i, j));
        }
    }
    m.sort();
    m
}

/// `compute_comparison_indices_length`: for each start (in order) the first pose at or after it whose distance is
/// nearest to the start's plus `len`, if nearer than `tol`; the starts without one are left out (the toolbox then
/// pairs the k-th entry with the k-th pose)
fn comparisons(dist: &[f64], len: f64, tol: f64) -> Vec<usize> {
    let n = dist.len();
    let mut out = Vec::new();
    for idx in 0..n {
        let target = dist[idx] + len;
        // (the distances do not decrease) the nearest is next to the first one not below the target
        let k = idx + dist[idx..].partition_point(|&d| d < target);
        let mut best: Option<(f64, usize)> = None;
        for c in [k.wrapping_sub(1), k] {
            if c >= idx && c < n {
                let e = (dist[c] - target).abs();
                if e < tol && best.map_or(true, |b| e < b.0) {
                    best = Some((e, c));
                }
            }
        }
        if let Some((_, mut c)) = best {
            // the first of equal distances
            while c > idx && dist[c - 1] == dist[c] {
                c -= 1;
            }
            out.push(c);
        }
    }
    out
}

/// the angles (z, y, x) of R = Rz Ry Rx (`euler_from_matrix(.., 'rzyx')`)
fn euler_zyx(m: &R) -> [f64; 3] {
    let cy = (m[(0, 0)] * m[(0, 0)] + m[(1, 0)] * m[(1, 0)]).sqrt();
    if cy > 4.0 * f64::EPSILON {
        [m[(1, 0)].atan2(m[(0, 0)]), (-m[(2, 0)]).atan2(cy), m[(2, 1)].atan2(m[(2, 2)])]
    } else {
        [0.0, (-m[(2, 0)]).atan2(cy), (-m[(1, 2)]).atan2(m[(1, 1)])]
    }
}

pub struct Sample {
    pub len: f64,
    pub t: f64,
    pub trans: f64,
    pub rot_deg: f64,
    pub yaw_deg: f64,
    pub grav_deg: f64,
}

fn mean(v: impl Iterator<Item = f64>) -> f64 {
    let (mut s, mut n) = (0.0, 0usize);
    for x in v {
        s += x;
        n += 1;
    }
    if n == 0 {
        f64::NAN
    } else {
        s / n as f64
    }
}

fn median(mut v: Vec<f64>) -> f64 {
    if v.is_empty() {
        return f64::NAN;
    }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    }
}

fn slerp_at(g: &Poses, t: f64) -> Option<(V, UnitQuaternion<f64>)> {
    let n = g.t.len();
    if t < g.t[0] || t > g.t[n - 1] {
        return None;
    }
    let j = g.t.partition_point(|&x| x < t).clamp(1, n - 1);
    let (a, b) = (g.t[j - 1], g.t[j]);
    if b - a > 0.1 {
        return None;
    }
    let u = if b > a { (t - a) / (b - a) } else { 0.0 };
    let p = g.p[j - 1] * (1.0 - u) + g.p[j] * u;
    let q = g.q[j - 1].try_slerp(&g.q[j], u, 1e-9).unwrap_or(g.q[j - 1]);
    Some((p, q))
}

/// The relative errors of one trajectory: (matched poses, path length of the matched ground truth, samples)
pub fn relative(gt: &Poses, es: &Poses, lens: &[f64], interp: bool) -> (usize, f64, Vec<Sample>) {
    let (mut te, mut pe, mut re, mut pg, mut rg): (Vec<f64>, Vec<V>, Vec<R>, Vec<V>, Vec<R>) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
    if interp {
        for i in 0..es.t.len() {
            if let Some((p, q)) = slerp_at(gt, es.t[i]) {
                te.push(es.t[i]);
                pe.push(es.p[i]);
                re.push(es.q[i].to_rotation_matrix().into_inner());
                pg.push(p);
                rg.push(q.to_rotation_matrix().into_inner());
            }
        }
    } else {
        for (i, j) in associate(&es.t, &gt.t, 0.02) {
            te.push(es.t[i]);
            pe.push(es.p[i]);
            re.push(es.q[i].to_rotation_matrix().into_inner());
            pg.push(gt.p[j]);
            rg.push(gt.q[j].to_rotation_matrix().into_inner());
        }
    }
    let n = te.len();
    let mut dist = vec![0.0; n];
    for i in 1..n {
        dist[i] = dist[i - 1] + (pg[i] - pg[i - 1]).norm();
    }
    let mut out = Vec::new();
    for &len in lens {
        let cmp = comparisons(&dist, len, 0.2 * len);
        if cmp.len() < 2 {
            continue; // ("Too few samples! Will not compute.")
        }
        for (i, &j) in cmp.iter().enumerate() {
            // T_c1^-1 T_c2 and T_m1^-1 T_m2; error = (T_m1^-1 T_m2)^-1 (T_c1^-1 T_c2), turned into the world by R_c2
            let r_c12 = re[i].transpose() * re[j];
            let t_c12 = re[i].transpose() * (pe[j] - pe[i]);
            let r_m12 = rg[i].transpose() * rg[j];
            let t_m12 = rg[i].transpose() * (pg[j] - pg[i]);
            let r_err = r_m12.transpose() * r_c12;
            let t_err = r_m12.transpose() * (t_c12 - t_m12);
            let r_w = re[j] * r_err * re[j].transpose();
            let ang = (((r_w.trace() - 1.0) / 2.0).clamp(-1.0, 1.0)).acos().to_degrees();
            let e = euler_zyx(&r_w);
            out.push(Sample { len, t: te[i], trans: (re[j] * t_err).norm(), rot_deg: ang, yaw_deg: e[0].abs().to_degrees(), grav_deg: (e[1] * e[1] + e[2] * e[2]).sqrt().to_degrees() });
        }
    }
    (n, dist.last().copied().unwrap_or(0.0), out)
}

fn option(argv: &[String], flag: &str) -> Option<String> {
    argv.iter().position(|a| a == flag).and_then(|k| argv.get(k + 1).cloned())
}

/// one line (and with `detail` the table per length) for the samples of a trajectory
fn report(out: &mut dyn std::io::Write, name: &str, n: usize, path: f64, s: &[Sample], lens: &[f64], detail: bool) {
    let tp = mean(s.iter().map(|x| 100.0 * x.trans / x.len));
    let rp = mean(s.iter().map(|x| x.rot_deg / x.len));
    let mut line = format!("{:<28} poses {:>5} path {:.1} m | rel. translation {:.3} % rotation {:.4} deg/m ({} samples) |", name, n, path, tp, rp, s.len());
    for &l in lens {
        let v: Vec<&Sample> = s.iter().filter(|x| x.len == l).collect();
        if v.is_empty() {
            continue;
        }
        line += &format!(" {}m {:.3} % {:.4}", l, mean(v.iter().map(|x| 100.0 * x.trans / l)), mean(v.iter().map(|x| x.rot_deg / l)));
    }
    let _ = writeln!(out, "{line}");
    if detail {
        let _ = writeln!(out, "  length   samples  trans mean [m]  median    rmse   mean [%]  rot mean [deg]  [deg/m]  yaw [deg]  gravity [deg]");
        for &l in lens {
            let v: Vec<&Sample> = s.iter().filter(|x| x.len == l).collect();
            if v.is_empty() {
                continue;
            }
            let _ = writeln!(
                out,
                "  {:>6} {:>9} {:>15.4} {:>7.4} {:>7.4} {:>10.4} {:>15.4} {:>8.5} {:>10.4} {:>14.4}",
                l,
                v.len(),
                mean(v.iter().map(|x| x.trans)),
                median(v.iter().map(|x| x.trans).collect()),
                mean(v.iter().map(|x| x.trans * x.trans)).sqrt(),
                mean(v.iter().map(|x| 100.0 * x.trans / l)),
                mean(v.iter().map(|x| x.rot_deg)),
                mean(v.iter().map(|x| x.rot_deg / l)),
                mean(v.iter().map(|x| x.yaw_deg)),
                mean(v.iter().map(|x| x.grav_deg))
            );
        }
    }
}

pub fn run(argv: &[String], out: &mut dyn std::io::Write) -> Result<(), String> {
    let lens: Vec<f64> = match option(argv, "--lens") {
        Some(s) => s.split(',').map(|v| v.trim().parse::<f64>().map_err(|_| format!("--lens: '{v}' is not a number"))).collect::<Result<_, _>>()?,
        None => vec![40.0, 60.0, 80.0, 100.0, 120.0],
    };
    let dump = option(argv, "--dump");
    let (xyzw, interp, detail) = (argv.iter().any(|a| a == "--xyzw"), argv.iter().any(|a| a == "--interp"), argv.iter().any(|a| a == "--detail"));
    let pairs = argv.iter().any(|a| a == "--pairs");
    let mut files: Vec<&String> = Vec::new();
    let mut k = 0;
    while k < argv.len() {
        match argv[k].as_str() {
            "--lens" | "--dump" => k += 1,
            a if a.starts_with("--") => {}
            _ => files.push(&argv[k]),
        }
        k += 1;
    }
    if files.len() < 2 || (pairs && files.len() % 2 != 0) {
        return Err(format!("usage: {USAGE}"));
    }
    // (ground truth, trajectory) of every evaluation
    let jobs: Vec<(&String, &String)> = if pairs { files.chunks(2).map(|c| (c[0], c[1])).collect() } else { files[1..].iter().map(|f| (files[0], *f)).collect() };
    let mut dump_f = match dump {
        Some(p) => Some(std::io::BufWriter::new(std::fs::File::create(&p).map_err(|e| format!("{p}: {e}"))?)),
        None => None,
    };
    let mut gt_of: Option<(&String, Poses)> = None;
    let mut all: Vec<Sample> = Vec::new();
    let (mut n_all, mut path_all, mut n_seq) = (0usize, 0.0, 0usize);
    for (g, f) in &jobs {
        if gt_of.as_ref().map(|x| x.0 != *g).unwrap_or(true) {
            gt_of = Some((*g, load(g, false)?));
        }
        let gt = &gt_of.as_ref().unwrap().1;
        let es = load(f, !xyzw)?;
        let (n, path, s) = relative(gt, &es, &lens, interp);
        let name = crate::np::basename(f).replace(".txt", "");
        if s.is_empty() {
            let _ = writeln!(out, "{:<28} poses {:>5} path {:.1} m | no sub-trajectory of {} m", name, n, path, lens.iter().map(|l| format!("{l}")).collect::<Vec<_>>().join(", "));
            continue;
        }
        report(out, &name, n, path, &s, &lens, detail);
        if let Some(d) = dump_f.as_mut() {
            use std::io::Write;
            let _ = writeln!(d, "# {name}: length t_start trans[m] rot[deg] yaw[deg] gravity[deg]");
            for x in &s {
                let _ = writeln!(d, "{} {:.6} {:.6} {:.6} {:.6} {:.6}", x.len, x.t, x.trans, x.rot_deg, x.yaw_deg, x.grav_deg);
            }
        }
        n_all += n;
        path_all += path;
        n_seq += 1;
        all.extend(s);
    }
    // the leader board's overall figure: the mean over the samples of all the sequences
    if pairs && n_seq > 1 {
        report(out, &format!("all ({n_seq} sequences)"), n_all, path_all, &all, &lens, detail);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `n` poses 0.5 m and 0.05 s apart along the x axis, the body's axes those of the world
    fn line(n: usize) -> Poses {
        Poses { t: (0..n).map(|i| 0.05 * i as f64).collect(), p: (0..n).map(|i| V::new(0.5 * i as f64, 0.0, 0.0)).collect(), q: vec![UnitQuaternion::identity(); n] }
    }

    #[test]
    fn stamps_are_paired_nearest_first() {
        assert_eq!(associate(&[0.0, 0.1, 0.2], &[0.005, 0.095, 0.3], 0.02), vec![(0, 0), (1, 1)]);
        // one ground-truth stamp within reach of two: it goes to the nearer
        assert_eq!(associate(&[0.0, 0.01], &[0.008], 0.02), vec![(1, 0)]);
    }

    #[test]
    fn ends_are_the_poses_nearest_in_path_length() {
        let dist: Vec<f64> = (0..=100).map(|i| i as f64).collect();
        let c = comparisons(&dist, 40.0, 8.0);
        // every start up to 60 m has its end 40 m on; from there the last pose serves while it is less than 8 m short
        assert_eq!(c.len(), 68);
        assert_eq!((c[0], c[60], c[61], c[67]), (40, 100, 100, 100));
        // of poses at the same path length the first; a start without an end is left out
        assert_eq!(comparisons(&[0.0, 1.0, 1.0, 1.0, 2.0], 1.0, 0.2), vec![1, 4, 4, 4]);
    }

    #[test]
    fn a_scale_error_is_a_translation_error_in_percent() {
        let gt = line(1001);
        let es = Poses { t: gt.t.clone(), p: gt.p.iter().map(|p| p * 1.01).collect(), q: gt.q.clone() };
        let (n, path, s) = relative(&gt, &es, &[40.0, 120.0], false);
        assert_eq!(n, 1001);
        assert!((path - 500.0).abs() < 1e-9);
        // 1001 - 80 starts with the end 40 m on and 15 more that end at the last pose, less than 8 m short; the same
        // for 120 m (240 poses on, 24 m)
        assert_eq!(s.iter().filter(|x| x.len == 40.0).count(), 921 + 15);
        assert_eq!(s.iter().filter(|x| x.len == 120.0).count(), 761 + 47);
        for x in s.iter().filter(|x| x.t <= 0.05 * 760.0) {
            assert!((x.trans - 0.01 * x.len).abs() < 1e-9, "{} m at {} s: {}", x.len, x.t, x.trans);
            assert!(x.rot_deg < 1e-5);
        }
    }

    #[test]
    fn a_heading_drift_is_a_rotation_error_about_the_vertical() {
        let gt = line(401);
        let rate = 1e-4; // rad per pose
        let es = Poses { t: gt.t.clone(), p: gt.p.clone(), q: (0..401).map(|i| UnitQuaternion::from_euler_angles(0.0, 0.0, rate * i as f64)).collect() };
        let (_, _, s) = relative(&gt, &es, &[40.0], false);
        let want = (80.0 * rate).to_degrees();
        for x in s.iter().filter(|x| x.t <= 0.05 * 320.0) {
            assert!((x.rot_deg - want).abs() < 1e-6 && (x.yaw_deg - want).abs() < 1e-6 && x.grav_deg < 1e-6, "{} {} {}", x.rot_deg, x.yaw_deg, x.grav_deg);
        }
    }

    #[test]
    fn the_frame_of_the_estimate_does_not_matter() {
        // a circle of 30 m radius, the body turning with the path, and the same trajectory in another world frame
        let n = 1200;
        let gt = Poses {
            t: (0..n).map(|i| 0.05 * i as f64).collect(),
            p: (0..n).map(|i| { let a = i as f64 * 0.5 / 30.0; V::new(30.0 * a.cos(), 30.0 * a.sin(), 0.002 * i as f64) }).collect(),
            q: (0..n).map(|i| UnitQuaternion::from_euler_angles(0.1, -0.2, i as f64 * 0.5 / 30.0)).collect(),
        };
        let w = UnitQuaternion::from_euler_angles(0.4, -0.7, 2.0);
        let es = Poses { t: gt.t.clone(), p: gt.p.iter().map(|p| w * p + V::new(5.0, -3.0, 2.0)).collect(), q: gt.q.iter().map(|q| w * q).collect() };
        let (_, _, s) = relative(&gt, &es, &[40.0, 60.0, 80.0, 100.0, 120.0], false);
        assert!(s.len() > 4000);
        for x in &s {
            assert!(x.trans < 1e-9 && x.rot_deg < 1e-5, "{} m at {} s: {} m {} deg", x.len, x.t, x.trans, x.rot_deg);
        }
    }
}
