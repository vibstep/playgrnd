//! `srif-eval ate`: the port of eval_traj.py. Absolute trajectory error of estimator outputs (t x y z ... per line)
//! against a ground truth in EuRoC layout (<dir>/state_groundtruth_estimate0/data.csv, or <dir>/mocap0/data.csv as
//! for TUM-VI and LaMAria; t[ns], x, y, z, ...): RMSE of position after SE(3) alignment, after yaw + translation
//! alignment and after similarity alignment (with its scale), end drift after alignment of the start, and the last
//! two columns of the last evaluated row (run time in ms, number of gated observations).
//! Ground truth with gaps (TUM-VI outdoors: motion capture at the start and at the end only) is handled as in the
//! Python tool: poses outside the ground truth span or inside a gap longer than 0.2 s are left out.

use crate::np::{self, ff, fw, M3, V3};
use crate::plot;

/// One evaluated trajectory, kept for the plot.
pub struct Evaluated {
    pub name: String,
    pub tt: Vec<f64>,
    pub ate_se3: f64,
    pub aligned: Vec<V3>,
    pub gt: Vec<V3>,
}

#[derive(Clone, Copy, PartialEq)]
enum Fit {
    Se3,
    Yaw,
    Sim3,
}

/// Mean of the rows (numpy `X.mean(0)`: sequential sums).
fn mean0(x: &[V3]) -> V3 {
    let n = x.len() as f64;
    let mut m = [0.0; 3];
    for k in 0..3 {
        m[k] = np::seq_sum(x.iter().map(|p| p[k])) / n;
    }
    m
}

/// R, t, s minimizing |s R X + t - Y| (the `umeyama` of eval_traj.py, same order of operations).
fn umeyama(x: &[V3], y: &[V3], fit: Fit) -> Result<(M3, V3, f64), String> {
    let n = x.len();
    let (mx, my) = (mean0(x), mean0(y));
    let a: Vec<V3> = x.iter().map(|p| np::sub(*p, mx)).collect();
    let b: Vec<V3> = y.iter().map(|p| np::sub(*p, my)).collect();
    let (r, s);
    if fit == Fit::Yaw {
        // H = A[:, :2].T @ B[:, :2]
        let h = |i: usize, j: usize| np::gemm_dot(n, |k| a[k][i], |k| b[k][j]);
        let th = (h(0, 1) - h(1, 0)).atan2(h(0, 0) + h(1, 1));
        r = [[th.cos(), -th.sin(), 0.0], [th.sin(), th.cos(), 0.0], [0.0, 0.0, 1.0]];
        s = 1.0;
    } else {
        // U, S, Vt = svd(B.T @ A / n)
        let mut h = nalgebra::Matrix3::<f64>::zeros();
        for i in 0..3 {
            for j in 0..3 {
                h[(i, j)] = np::gemm_dot(n, |k| b[k][i], |k| a[k][j]) / n as f64;
            }
        }
        if h.iter().any(|v| !v.is_finite()) {
            return Err("numpy.linalg.LinAlgError: SVD did not converge".into());
        }
        let svd = h.svd(true, true);
        let (u, vt, sv) = (svd.u.unwrap(), svd.v_t.unwrap(), svd.singular_values);
        let dd = u.determinant() * vt.determinant();
        let d = if dd > 0.0 {
            1.0
        } else if dd < 0.0 {
            -1.0
        } else {
            dd
        };
        let mut ud: M3 = [[0.0; 3]; 3];
        let mut v: M3 = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                ud[i][j] = u[(i, j)] * if j == 2 { d } else { 1.0 };
                v[i][j] = vt[(i, j)];
            }
        }
        r = np::mm(&ud, &v);
        s = if fit == Fit::Sim3 {
            // (S * diag(D)).sum() / A.var(0).sum()
            let ma = mean0(&a);
            let mut var = [0.0; 3];
            for k in 0..3 {
                var[k] = np::seq_sum(a.iter().map(|p| (p[k] - ma[k]) * (p[k] - ma[k]))) / n as f64;
            }
            ((sv[0] + sv[1]) + sv[2] * d) / ((var[0] + var[1]) + var[2])
        } else {
            1.0
        };
    }
    // t = my - (s * R) @ mx
    let mut sr = r;
    for row in sr.iter_mut() {
        for e in row.iter_mut() {
            *e *= s;
        }
    }
    Ok((r, np::sub(my, np::mv(&sr, mx)), s))
}

/// (s * (R @ P.T)).T + t
fn apply(r: &M3, t: V3, s: f64, p: V3) -> V3 {
    [s * np::dot3f(r[0], p) + t[0], s * np::dot3f(r[1], p) + t[1], s * np::dot3f(r[2], p) + t[2]]
}

/// os.path.join of two components.
fn join(a: &str, b: &str) -> String {
    if a.is_empty() || a.ends_with('/') {
        format!("{a}{b}")
    } else {
        format!("{a}/{b}")
    }
}

/// The printed line of one trajectory (None with its text when too short), and the data of the plot.
fn evaluate(file: &str, gt_t: &[f64], gt: &np::Table, gap: f64) -> Result<(String, Option<Evaluated>), String> {
    let e = np::loadtxt(file, false)?;
    if !e.two_dim() || e.rows < 20 {
        return Ok((format!("{}: too short", np::basename(file)), None));
    }
    if e.cols < 4 {
        return Err(format!("ValueError: {file}: {} columns, expected t x y z ...", e.cols));
    }
    // poses inside the ground truth span and not inside one of its gaps
    let ng = gt_t.len();
    let rows: Vec<usize> = (0..e.rows)
        .filter(|&i| {
            let t = e.at(i, 0);
            let j = np::searchsorted(gt_t, t).clamp(1, ng - 1);
            t >= gt_t[0] && t <= gt_t[ng - 1] && gt_t[j] - gt_t[j - 1] < gap
        })
        .collect();
    let n = rows.len();
    let gcol: Vec<Vec<f64>> = (1..4).map(|c| gt.col(c)).collect();
    let g: Vec<V3> = rows
        .iter()
        .map(|&i| {
            let t = e.at(i, 0);
            [np::interp(t, gt_t, &gcol[0]), np::interp(t, gt_t, &gcol[1]), np::interp(t, gt_t, &gcol[2])]
        })
        .collect();
    let p: Vec<V3> = rows.iter().map(|&i| [e.at(i, 1), e.at(i, 2), e.at(i, 3)]).collect();

    let mut rmse = [0.0; 3];
    let mut scale = 1.0;
    let mut aligned = Vec::new();
    for (k, fit) in [Fit::Se3, Fit::Yaw, Fit::Sim3].into_iter().enumerate() {
        let (r, t, s) = umeyama(&p, &g, fit)?;
        let a: Vec<V3> = p.iter().map(|q| apply(&r, t, s, *q)).collect();
        let e2: Vec<f64> = a
            .iter()
            .zip(&g)
            .map(|(a, g)| {
                let d = np::sub(*a, *g);
                (d[0] * d[0] + d[1] * d[1]) + d[2] * d[2]
            })
            .collect();
        rmse[k] = np::pairwise_mean(&e2).sqrt();
        if fit == Fit::Sim3 {
            scale = s;
        }
        if fit == Fit::Se3 {
            aligned = a;
        }
    }
    // end drift after yaw + translation alignment of the first 5 % (at least 10 poses)
    let n0 = (n / 20).max(10).min(n);
    let (r, t, _) = umeyama(&p[..n0], &g[..n0], Fit::Yaw)?;
    let drift = np::norm(&np::sub(apply(&r, t, 1.0, p[n - 1]), g[n - 1]));
    let steps: Vec<f64> = g
        .windows(2)
        .map(|w| {
            let d = np::sub(w[1], w[0]);
            ((d[0] * d[0] + d[1] * d[1]) + d[2] * d[2]).sqrt()
        })
        .collect();
    let path = np::pairwise_sum(&steps);
    let name = np::basename(file).replace(".txt", "");
    let last = rows[n - 1];
    let line = format!(
        "{:<28} frames {:>5} path {} m | ATE se3 {} m | yaw-only {} m | sim3 {} m scale {} | end drift (start-aligned) {} m | time {} s, gated {}",
        name,
        n,
        fw(path, 6, 1),
        ff(rmse[0], 3),
        ff(rmse[1], 3),
        ff(rmse[2], 3),
        ff(scale, 3),
        ff(drift, 3),
        ff(e.at(last, e.cols - 1) / 1000.0, 0),
        np::py_int(e.at(last, e.cols - 2))?
    );
    let t0 = e.at(rows[0], 0);
    let tt = rows.iter().map(|&i| e.at(i, 0) - t0).collect();
    Ok((line, Some(Evaluated { name, tt, ate_se3: rmse[0], aligned, gt: g })))
}

/// The value following `flag` in the arguments, as `sys.argv[sys.argv.index(flag) + 1]`.
fn option(argv: &[String], flag: &str) -> Result<Option<String>, String> {
    match argv.iter().position(|a| a == flag) {
        None => Ok(None),
        Some(k) => argv.get(k + 1).cloned().map(Some).ok_or_else(|| "IndexError: list index out of range".to_string()),
    }
}

fn remove(args: &mut Vec<String>, v: &str) -> Result<(), String> {
    match args.iter().position(|a| a == v) {
        Some(k) => {
            args.remove(k);
            Ok(())
        }
        None => Err("ValueError: list.remove(x): x not in list".into()),
    }
}

pub const USAGE: &str = "srif-eval ate <ground truth dir> <trajectory> [<trajectory> ...] [--plot fig.svg] [--title text] [--gap <s>]";

/// `argv`: the arguments after `ate`. Prints one line per trajectory; an error ends the run with the last line of
/// the error of the Python tool on the standard error.
pub fn run(argv: &[String], out: &mut dyn std::io::Write) -> Result<(), String> {
    let mut args: Vec<String> = argv.iter().filter(|a| !a.starts_with("--")).cloned().collect();
    let plot_file = option(argv, "--plot")?;
    let title = option(argv, "--title")?.unwrap_or_default();
    if let Some(p) = plot_file.as_deref().filter(|p| !p.is_empty()) {
        remove(&mut args, p)?;
    }
    if !title.is_empty() {
        remove(&mut args, &title)?;
    }
    // (--gap <s>, not in the Python tool: a ground truth with poses farther apart than 0.2 s is one with gaps there,
    // and the estimate inside a gap is left out; a ground truth at a lower rate gives its spacing)
    let gap = match option(argv, "--gap")? {
        Some(g) => {
            remove(&mut args, &g)?;
            g.parse::<f64>().map_err(|_| format!("--gap {g}: a number of seconds expected"))?
        }
        None => 0.2,
    };
    if args.is_empty() {
        return Err(format!("usage: {USAGE}"));
    }
    let dir = &args[0];
    let mut gtf = join(&join(dir, "state_groundtruth_estimate0"), "data.csv");
    if !std::path::Path::new(&gtf).exists() {
        gtf = join(&join(dir, "mocap0"), "data.csv"); // TUM-VI, LaMAria
    }
    let gt = np::loadtxt(&gtf, true)?;
    if !gt.two_dim() {
        return Err("IndexError: too many indices for array: array is 1-dimensional, but 2 were indexed".into());
    }
    if gt.cols < 4 {
        return Err(format!("ValueError: {gtf}: {} columns, expected t x y z ...", gt.cols));
    }
    let gt_t: Vec<f64> = (0..gt.rows).map(|i| gt.at(i, 0) * 1e-9).collect();

    let mut res: Vec<Evaluated> = Vec::new();
    for f in &args[1..] {
        let (line, ev) = evaluate(f, &gt_t, &gt, gap)?;
        let _ = writeln!(out, "{line}");
        if let Some(ev) = ev {
            // a dictionary keyed by the name: a repeated name replaces the earlier result
            match res.iter().position(|r| r.name == ev.name) {
                Some(k) => res[k] = ev,
                None => res.push(ev),
            }
        }
    }
    if let Some(p) = plot_file.filter(|p| !p.is_empty()) {
        if !res.is_empty() {
            let _ = out.flush();
            plot::write(&p, &title, &res)?;
        }
    }
    Ok(())
}
