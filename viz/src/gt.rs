//! A ground truth beside the estimate (`srif-viz serve --gt <file or folder>`): the reference trajectory of a
//! dataset, moved onto the estimated one and drawn as one more line; the page also shows how far the current frame
//! is from it.
//!
//! Read: a CSV in EuRoC layout (`#timestamp [ns], p_x, p_y, p_z, ...`; in a folder:
//! `state_groundtruth_estimate0/data.csv`, `mocap0/data.csv` or `gt/data.csv`), or a text file with lines
//! `t[s] x y z ...`. Times are those of the recording's clock, as the frames of the record have them.
//!
//! The ground truth has its own world. Both worlds have z up, so the move is a turn about the vertical and a shift
//! (four numbers), fitted by least squares to the frames that have a ground truth. Where the ground truth covers
//! less than half of the run (motion capture at the two ends of a long walk), only its first stretch is fitted:
//! the distance at the other end then is the drift of the run.
use crate::state::State;

pub struct Gt {
    pub t: Vec<f64>,
    pub p: Vec<[f64; 3]>,
    /// two samples further apart than this have a hole between them
    pub gap: f64,
}

/// the move of the ground truth onto the estimate (scene coordinates before the origin is taken off)
#[derive(Clone, Copy)]
pub struct Fit {
    pub psi: f64,
    pub tau: [f64; 3],
    /// frames used; root mean square distance over them; "all" or "start"
    pub n: usize,
    pub rms: f64,
    pub start_only: bool,
}
impl Fit {
    pub fn apply(&self, g: [f64; 3]) -> [f64; 3] {
        let (s, c) = self.psi.sin_cos();
        [c * g[0] - s * g[1] + self.tau[0], s * g[0] + c * g[1] + self.tau[1], g[2] + self.tau[2]]
    }
}

pub fn load(path: &str) -> Result<Gt, String> {
    let mut file = path.to_string();
    if std::path::Path::new(path).is_dir() {
        let found = ["state_groundtruth_estimate0/data.csv", "mocap0/data.csv", "gt/data.csv"].iter().map(|n| format!("{}/{}", path, n)).find(|f| std::path::Path::new(f).is_file());
        file = found.ok_or_else(|| format!("{}: no state_groundtruth_estimate0/data.csv, mocap0/data.csv or gt/data.csv", path))?;
    }
    let txt = std::fs::read_to_string(&file).map_err(|e| format!("{}: {}", file, e))?;
    let mut g = Gt { t: Vec::new(), p: Vec::new(), gap: 0.25 };
    for l in txt.lines() {
        let l = l.trim();
        if l.is_empty() || l.starts_with('#') {
            continue;
        }
        let csv = l.contains(',');
        let mut it = l.split(|c: char| c == ',' || c.is_whitespace()).filter(|x| !x.is_empty());
        let (Some(t), Some(x), Some(y), Some(z)) = (it.next(), it.next(), it.next(), it.next()) else { continue };
        let (Ok(x), Ok(y), Ok(z)) = (x.parse::<f64>(), y.parse::<f64>(), z.parse::<f64>()) else { continue };
        // (nanoseconds as an integer in a CSV: read exactly; seconds otherwise)
        let t = match (csv, t.parse::<i64>()) {
            (true, Ok(ns)) => ns as f64 * 1e-9,
            _ => match t.parse::<f64>() {
                Ok(s) => s,
                Err(_) => continue,
            },
        };
        if t.is_finite() && x.is_finite() && y.is_finite() && z.is_finite() && g.t.last().is_none_or(|&l| t > l) {
            g.t.push(t);
            g.p.push([x, y, z]);
        }
    }
    if g.t.len() < 2 {
        return Err(format!("{}: no trajectory (lines 't x y z ...' or 'timestamp[ns], x, y, z, ...')", file));
    }
    g.gap = Gt::gap_of(&g.t);
    Ok(g)
}

impl Gt {
    /// The longest step between two samples that is not a hole: 0.25 s for a reference at the camera's rate or
    /// above, three times its usual step for a slower one (a satellite fix every few images), at most 1 s.
    fn gap_of(t: &[f64]) -> f64 {
        let mut d: Vec<f64> = t.windows(2).map(|w| w[1] - w[0]).collect();
        d.sort_by(|a, b| a.total_cmp(b));
        d.get(d.len() / 2).map_or(0.25, |&m| (3.0 * m).clamp(0.25, 1.0))
    }
    /// the position at time `t`, between two samples at most `gap` seconds apart
    pub fn at(&self, t: f64, gap: f64) -> Option<[f64; 3]> {
        let k = self.t.partition_point(|&x| x <= t);
        if k == 0 || k >= self.t.len() {
            return None;
        }
        let (a, b) = (self.t[k - 1], self.t[k]);
        if b - a > gap {
            return None;
        }
        let w = (t - a) / (b - a);
        let (p, q) = (self.p[k - 1], self.p[k]);
        Some([p[0] + w * (q[0] - p[0]), p[1] + w * (q[1] - p[1]), p[2] + w * (q[2] - p[2])])
    }

    /// The fit to the trajectory the viewer shows (every segment in the scene's frame).
    pub fn fit(&self, s: &State) -> Option<Fit> {
        // (time, estimate, ground truth) of the frames that have both
        let mut pairs: Vec<(f64, [f64; 3], [f64; 3])> = Vec::new();
        let mut n_traj = 0usize;
        for e in s.traj.iter().filter(|e| e.valid) {
            n_traj += 1;
            if let Some(g) = self.at(e.t, self.gap) {
                pairs.push((e.t, s.xf_of(e.seg).apply(e.p), g));
            }
        }
        if pairs.len() < 20 {
            return None;
        }
        let mut start_only = 2 * pairs.len() < n_traj;
        if start_only {
            // the first stretch: up to the first hole of more than 5 s
            let cut = pairs.windows(2).position(|w| w[1].0 - w[0].0 > 5.0).map_or(pairs.len(), |i| i + 1);
            // (one stretch only, a flight between a take-off and a landing without one: that is all of it)
            start_only = cut < pairs.len();
            pairs.truncate(cut);
            if pairs.len() < 20 {
                return None;
            }
        }
        let n = pairs.len() as f64;
        let (mut pm, mut gm) = ([0.0f64; 3], [0.0f64; 3]);
        for (_, p, g) in &pairs {
            for a in 0..3 {
                pm[a] += p[a] / n;
                gm[a] += g[a] / n;
            }
        }
        let (mut sn, mut cs) = (0.0, 0.0);
        for (_, p, g) in &pairs {
            let (px, py, gx, gy) = (p[0] - pm[0], p[1] - pm[1], g[0] - gm[0], g[1] - gm[1]);
            sn += gx * py - gy * px;
            cs += gx * px + gy * py;
        }
        let psi = sn.atan2(cs);
        let (s_, c_) = psi.sin_cos();
        let tau = [pm[0] - (c_ * gm[0] - s_ * gm[1]), pm[1] - (s_ * gm[0] + c_ * gm[1]), pm[2] - gm[2]];
        let mut f = Fit { psi, tau, n: pairs.len(), rms: 0.0, start_only };
        let mut ss = 0.0;
        for (_, p, g) in &pairs {
            let q = f.apply(*g);
            ss += (q[0] - p[0]).powi(2) + (q[1] - p[1]).powi(2) + (q[2] - p[2]).powi(2);
        }
        f.rms = (ss / n).sqrt();
        Some(f)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn at_interpolates_and_respects_holes() {
        let g = Gt { t: vec![0.0, 1.0, 10.0], p: vec![[0.0, 0.0, 0.0], [2.0, 0.0, 1.0], [5.0, 5.0, 5.0]], gap: 0.25 };
        assert_eq!(Gt::gap_of(&[0.0, 0.01, 0.02, 5.0]), 0.25);
        assert_eq!(Gt::gap_of(&[0.0, 0.2, 0.4, 0.6]), 0.6000000000000001);
        assert_eq!(Gt::gap_of(&[0.0, 2.0, 4.0]), 1.0);
        assert_eq!(g.at(0.5, 2.0), Some([1.0, 0.0, 0.5]));
        assert_eq!(g.at(5.0, 2.0), None);
        assert_eq!(g.at(-1.0, 2.0), None);
        assert_eq!(g.at(11.0, 2.0), None);
    }
}
