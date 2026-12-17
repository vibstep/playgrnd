//! `srif bridge <tracks.txt> <trajectory> <out>`: the gaps of a run of several segments (restarts after a divergence or
//! a loss of tracking, `<trajectory>.seg`) bridged with the filter's own inertial model, and the segments joined into
//! one trajectory in one world frame.
//!
//! **Setup.** The run's settings come from the environment exactly as for `srif real` (the run scripts give both the
//! same environment: `srif/bridge.sh`), and the same functions build the inertial model: `io::load_rig` (the frame
//! times, the inertial samples of every frame interval, the noise densities `sa`, `sg` of the tracks file times
//! NOISE / NA / NG, the bias walks BAW / BGW, gravity GRAVITY, the Earth's rate EARTH*), `timing::setup`,
//! `calx::load_raw` (IMURAW) and `cal::setup` (the calibration states of CAL). The images and the label maps are not
//! read. Every frame interval is integrated by `nav::predict` / `nav::transition` (which take the RC pre-integrator with
//! PREINT=1), with the samples compensated by `Win::imu_c` and, with raw samples, cut by `CalX::slice_at` at the time
//! offsets.
//!
//! **One bridge.** Frames k = 0 .. N: frame 0 is b (the previous segment's last kept pose, or BRGBBACK seconds before
//! it), frame N is c (BRGCDELAY seconds into the next segment), the frames between are the recording's frames. Known
//! exactly: the full state at b (position and heading of b are the reference); of the state at c, in the next
//! segment's own world, what does not depend on that world: the velocity in the body frame, the direction of gravity in
//! the body frame (two components), the two biases (11 constraints). The estimate is the most probable trajectory
//! given the samples, the filter's noise model and these exact end conditions: an iterated Kalman smoother with one
//! terminal, noise-free measurement. With the current trajectory xh (the first one predicted forward from b), per
//! interval f_k = predict(xh_k) with its covariance Q_k (noise densities and bias walks of the filter), Phi_k the
//! transition at xh_k, d_k = xh_{k+1} [-] f_k; forward m_{k+1} = Phi_k m_k - d_k, P_{k+1} = Phi_k P_k Phi_k' + Q_k from
//! m_0 = 0, P_0 = 0; at N the residual r = z - h(xh_N) - H m_N, S = H P_N H', lambda_N = H' S^-1 r; backward
//! lambda_k = Phi_k' lambda_{k+1}, delta_k = m_k + P_k lambda_k, xh_k <- xh_k [+] delta_k. Iterated until the largest
//! position change is below BRGTOL; P is never inverted. The algebra of the smoother is in double.
//!
//! **The calibration across the gap** (BRGCAL): the inertial calibration states of the run (CAL tokens gm am td ta and
//! the further RC fields) are read at b and at c from the calibration table of `srif smooth` (BRGCALTAB) and, per
//! frame interval, interpolated linearly in time at the interval's middle (`interp`), held at b's values (`hold`), or
//! not applied (`off`: the samples as the data file has them).
//!
//! **Placement.** The next segment and all later ones are rotated about the vertical and translated so that the
//! segment's pose at c is the bridge's pose at c; the segments are otherwise rigid. The lines of the gap carry the
//! bridge's states with 0 observations and 0 points (bridge-only); the lines of the next segment between its first
//! pose and c, and with BRGBBACK the previous segment's lines after b, carry the bridge's states and keep their
//! observation counts (replaced).
//!
//! Output `<out>`: the joined trajectory, one line per frame from the first pose to the last, the format of
//! `io::traj_line` (lines not changed are copied as they are); `<out>.brg`: one line per bridge (`BRG_HEAD`).
use crate::Real;
use crate::calx::{CalVals, CalX};
use crate::config::{env_str, Config};
use crate::fmt::{g, g6, row};
use crate::mat::*;
use crate::nav::*;
use crate::points::Win;
use crate::pre::factor::NEXT;
use crate::restart::best_yaw;
use nalgebra::{SMatrix, SVector};

type M15d = SMatrix<f64, 15, 15>;
type V15d = SVector<f64, 15>;
type H11 = SMatrix<f64, 11, 15>;
type V11 = SVector<f64, 11>;
type M4d = SMatrix<f64, 4, 4>;
type V3d = nalgebra::Vector3<f64>;
type M3d = nalgebra::Matrix3<f64>;

fn d15(m: &M15) -> M15d {
    M15d::from_fn(|i, j| f64::from(m[(i, j)]))
}
fn m3d(m: &M3) -> M3d {
    M3d::from_fn(|i, j| f64::from(m[(i, j)]))
}
fn v3d(v: &V3) -> V3d {
    V3d::new(f64::from(v.x), f64::from(v.y), f64::from(v.z))
}
/// `nav::boxminus` (a [-] b) in double: the rotation is the one nearest to Rb' Ra, so that a state against itself is
/// exactly zero also when its attitude matrix is not exactly orthogonal (single precision)
fn boxminus_d(a: &Nav, b: &Nav) -> V15d {
    let m = m3d(&b.r).transpose() * m3d(&a.r);
    let r = nalgebra::Rotation3::from_matrix_eps(&m, 1e-15, 50, nalgebra::Rotation3::identity());
    let mut d = V15d::zeros();
    d.fixed_rows_mut::<3>(0).copy_from(&v3d(&(a.p - b.p)));
    d.fixed_rows_mut::<3>(3).copy_from(&r.scaled_axis());
    d.fixed_rows_mut::<3>(6).copy_from(&v3d(&(a.v - b.v)));
    d.fixed_rows_mut::<3>(9).copy_from(&v3d(&(a.ba - b.ba)));
    d.fixed_rows_mut::<3>(12).copy_from(&v3d(&(a.bg - b.bg)));
    d
}
fn sk(v: &V3d) -> M3d {
    M3d::new(0.0, -v.z, v.y, v.z, 0.0, -v.x, -v.y, v.x, 0.0)
}

/// how the inertial calibration states are applied across a gap
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum CalMode {
    /// linear in time between their values at b and at c
    Interp,
    /// b's values over the whole gap
    Hold,
    /// none (the samples as the data file has them)
    Off,
}
impl CalMode {
    pub fn name(&self) -> &'static str {
        match self {
            CalMode::Interp => "interp",
            CalMode::Hold => "hold",
            CalMode::Off => "off",
        }
    }
}

/// one frame interval of a bridge: the samples as the filter integrates them, and the further RC fields in force
pub struct Interval {
    pub imu: Vec<Imu>,
    pub ext: Option<[Real; NEXT]>,
}

/// the inertial calibration values a fraction `s` of the way from `a` to `b` (the states of `x.icols`; the rest as `a`)
pub fn lerp_cal(x: &CalX, a: &CalVals, b: &CalVals, s: f64) -> CalVals {
    let mut v = *a;
    for &(_, j) in &x.icols {
        v.imu_add(j, (s * f64::from(b.imu(j) - a.imu(j))) as Real);
    }
    v
}

/// The frame intervals between consecutive `nodes` (frame index, time): the samples of the frames in between (`imu[i]`:
/// from frame i - 1 to frame i; with raw samples, `CalX::slice_at` at the interval's time offsets), compensated with
/// the calibration values of the interval (`Win::imu_c`) at its middle as `mode` says.
pub fn intervals(w: &mut Win, imu: &[Vec<Imu>], nodes: &[(usize, f64)], vb: &CalVals, vc: &CalVals, mode: CalMode) -> Result<Vec<Interval>, String> {
    let (t0, t1) = (nodes[0].1, nodes[nodes.len() - 1].1);
    let span = t1 - t0;
    let keep = w.x.v;
    let mut out = Vec::with_capacity(nodes.len().saturating_sub(1));
    for p in nodes.windows(2) {
        let ((fa, ta), (fb, tb)) = (p[0], p[1]);
        if fb <= fa {
            w.x.v = keep;
            return Err(format!("frames out of order: {} then {}", fa, fb));
        }
        let s = if span > 0.0 { (0.5 * (ta + tb) - t0) / span } else { 0.0 };
        let v = match mode {
            CalMode::Off => CalVals::default(),
            CalMode::Hold => *vb,
            CalMode::Interp => lerp_cal(&w.x, vb, vc, s),
        };
        let raw: Vec<Imu> = if w.x.raw_on { w.x.slice_at(fa as i32, fb as i32, v.td, v.ta).0 } else { imu[fa + 1..=fb].concat() };
        let dt: f64 = raw.iter().map(|m| m.dt).sum();
        if raw.is_empty() || (dt - (tb - ta)).abs() > 0.05 {
            w.x.v = keep;
            return Err(format!("frames {} .. {} (t {} .. {}): the inertial samples cover {} s of {} s", fa, fb, g(ta, 12), g(tb, 12), g6(dt), g6(tb - ta)));
        }
        w.x.v = v;
        let c = w.imu_c(&raw).into_owned();
        out.push(Interval { imu: c, ext: if w.x.ext_on() { Some(v.ext) } else { None } });
    }
    w.x.v = keep;
    Ok(out)
}

fn set_ext(iv: &Interval) {
    if let Some(e) = &iv.ext {
        crate::pre::factor::set_ext(e);
    }
}

/// what is known at c (from the next segment's state there, in its own world): the velocity in the body frame, the
/// direction of gravity in the body frame with a basis of the plane orthogonal to it, the biases
pub struct Ends {
    pub vb: V3d,
    pub u: V3d,
    pub basis: [V3d; 2],
    pub ba: V3d,
    pub bg: V3d,
}
/// the rotation nearest to the attitude matrix, in double (in single precision a propagated attitude matrix is not
/// exactly orthogonal)
fn rot_d(m: &M3) -> M3d {
    nalgebra::Rotation3::from_matrix_eps(&m3d(m), 1e-15, 50, nalgebra::Rotation3::identity()).into_inner()
}
pub fn ends_of(x: &Nav) -> Ends {
    let r = rot_d(&x.r);
    let u = r.transpose() * V3d::new(0.0, 0.0, 1.0);
    let a = if u.x.abs() < 0.9 { V3d::new(1.0, 0.0, 0.0) } else { V3d::new(0.0, 1.0, 0.0) };
    let b1 = (a - u * a.dot(&u)).normalize();
    let b2 = u.cross(&b1);
    Ends { vb: r.transpose() * v3d(&x.v), u, basis: [b1, b2], ba: v3d(&x.ba), bg: v3d(&x.bg) }
}
/// z - h(x) of the 11 end conditions (body velocity 3, gravity direction 2, accelerometer bias 3, gyroscope bias 3)
/// and H, the Jacobian of h in the error coordinates of `nav::boxplus`
fn resid(x: &Nav, z: &Ends) -> (V11, H11) {
    let r = rot_d(&x.r);
    let vb = r.transpose() * v3d(&x.v);
    let u = r.transpose() * V3d::new(0.0, 0.0, 1.0);
    let mut res = V11::zeros();
    let mut h = H11::zeros();
    res.fixed_rows_mut::<3>(0).copy_from(&(z.vb - vb));
    h.fixed_view_mut::<3, 3>(0, 3).copy_from(&sk(&vb));
    h.fixed_view_mut::<3, 3>(0, 6).copy_from(&r.transpose());
    for a in 0..2 {
        res[3 + a] = -z.basis[a].dot(&u);
        h.fixed_view_mut::<1, 3>(3 + a, 3).copy_from(&(z.basis[a].transpose() * sk(&u)));
    }
    res.fixed_rows_mut::<3>(5).copy_from(&(z.ba - v3d(&x.ba)));
    res.fixed_rows_mut::<3>(8).copy_from(&(z.bg - v3d(&x.bg)));
    for a in 0..3 {
        h[(5 + a, 9 + a)] = 1.0;
        h[(8 + a, 12 + a)] = 1.0;
    }
    (res, h)
}
/// the size of the end conditions' misfit: body velocity (m/s), gravity direction (rad), biases
pub fn misfit(x: &Nav, z: &Ends) -> [f64; 4] {
    let (res, _) = resid(x, z);
    let u = rot_d(&x.r).transpose() * V3d::new(0.0, 0.0, 1.0);
    [res.fixed_rows::<3>(0).norm(), u.cross(&z.u).norm().atan2(u.dot(&z.u)), res.fixed_rows::<3>(5).norm(), res.fixed_rows::<3>(8).norm()]
}

/// the states predicted forward from `xb` over the intervals (the first trajectory of the iteration)
pub fn forward(w: &Win, xb: &Nav, iv: &[Interval]) -> Vec<Nav> {
    let mut x = Vec::with_capacity(iv.len() + 1);
    x.push(*xb);
    for (k, i) in iv.iter().enumerate() {
        set_ext(i);
        // the same call as the smoother's pass (with the covariance), so that its d_k is zero at this trajectory
        let mut q = M15::zeros();
        let n = predict(&w.g, &x[k], &i.imu, w.sa, w.sg, Some(&mut q));
        x.push(n);
    }
    x
}

/// one pass of the smoother at the trajectory `xh`
pub struct Pass {
    /// the correction of every state (error coordinates)
    pub delta: Vec<V15d>,
    /// r' S^-1 r, and r = z - h(xh_N) - H m_N
    pub chi2: f64,
    pub r: V11,
    /// the posterior covariance at c (error coordinates at xh_N) and of the placement: position (3) and heading
    /// (rotation about the world's vertical)
    pub pplus: M15d,
    pub cov4: M4d,
}
pub fn pass(w: &Win, xh: &[Nav], iv: &[Interval], z: &Ends) -> Result<Pass, String> {
    let n = iv.len();
    assert_eq!(xh.len(), n + 1);
    let mut phi: Vec<M15d> = Vec::with_capacity(n);
    let mut m: Vec<V15d> = Vec::with_capacity(n + 1);
    let mut p: Vec<M15d> = Vec::with_capacity(n + 1);
    m.push(V15d::zeros());
    p.push(M15d::zeros());
    for k in 0..n {
        set_ext(&iv[k]);
        let mut q = M15::zeros();
        let f = predict(&w.g, &xh[k], &iv[k].imu, w.sa, w.sg, Some(&mut q));
        let ph = d15(&transition(&w.g, &xh[k], &iv[k].imu, None));
        let dk = boxminus_d(&xh[k + 1], &f);
        let mk = ph * m[k] - dk;
        let pk = ph * p[k] * ph.transpose() + d15(&q);
        m.push(mk);
        p.push(0.5 * (pk + pk.transpose()));
        phi.push(ph);
    }
    let (r0, h) = resid(&xh[n], z);
    let r = r0 - h * m[n];
    let s = h * p[n] * h.transpose();
    let s = 0.5 * (s + s.transpose());
    let ch = match s.cholesky() {
        Some(c) => c,
        None => return Err("the covariance of the end conditions at c is not positive definite (no noise or no bias walk?)".into()),
    };
    let sir = ch.solve(&r);
    let chi2 = r.dot(&sir);
    let mut lam: V15d = h.transpose() * sir;
    let mut delta = vec![V15d::zeros(); n + 1];
    delta[n] = m[n] + p[n] * lam;
    for k in (0..n).rev() {
        lam = phi[k].transpose() * lam;
        delta[k] = m[k] + p[k] * lam;
    }
    let hp = h * p[n];
    let pplus = p[n] - hp.transpose() * ch.solve(&hp);
    let rn = m3d(&xh[n].r);
    let mut j = SMatrix::<f64, 4, 15>::zeros();
    for a in 0..3 {
        j[(a, a)] = 1.0;
        j[(3, 3 + a)] = rn[(2, a)];
    }
    let cov4 = j * pplus * j.transpose();
    Ok(Pass { delta, chi2, r, pplus, cov4 })
}

/// the result of a bridge
pub struct Sol {
    /// the states written (iterate `out_iter`), the first iterate (the single linearized pass), the last one
    pub x: Vec<Nav>,
    pub x1: Vec<Nav>,
    pub xl: Vec<Nav>,
    pub out_iter: usize,
    pub iters: usize,
    pub converged: bool,
    /// the largest position change of each iteration
    pub steps: Vec<f64>,
    /// of the first iterate: r' S^-1 r (11 degrees of freedom) and the residual r
    pub chi2: f64,
    pub r1: V11,
    /// of the iterate written: the posterior covariance of the placement at c (position, heading)
    pub cov4: M4d,
}

/// The bridge from `xb` (exact) to the end conditions of `xc` over the intervals `iv`: iterations until the largest
/// position change is below `tol` (at most `max_iter`); the iterate `out_iter` is the one written (1: the single
/// linearized pass; more than the iterations made: the last).
pub fn solve(w: &Win, xb: &Nav, xc: &Nav, iv: &[Interval], out_iter: usize, max_iter: usize, tol: f64) -> Result<Sol, String> {
    let z = ends_of(xc);
    let mut xh = forward(w, xb, iv);
    let (mut x1, mut xo): (Option<Vec<Nav>>, Option<(Vec<Nav>, M4d)>) = (None, None);
    let (mut chi2, mut r1) = (f64::NAN, V11::zeros());
    let mut steps = Vec::new();
    let mut converged = false;
    let mut last4 = M4d::zeros();
    let out_iter = out_iter.max(1);
    for it in 1..=max_iter.max(1) {
        let ps = pass(w, &xh, iv, &z)?;
        let mut big: f64 = 0.0;
        for (x, d) in xh.iter_mut().zip(&ps.delta) {
            big = big.max(d.fixed_rows::<3>(0).norm());
            let dr: [Real; 15] = std::array::from_fn(|i| d[i] as Real);
            *x = boxplus(x, &dr);
        }
        if !big.is_finite() {
            return Err(format!("iteration {}: the correction is not finite", it));
        }
        steps.push(big);
        if it == 1 {
            x1 = Some(xh.clone());
            chi2 = ps.chi2;
            r1 = ps.r;
        }
        if it == out_iter {
            xo = Some((xh.clone(), ps.cov4));
        }
        last4 = ps.cov4;
        if big < tol {
            converged = true;
            break;
        }
    }
    let iters = steps.len();
    let (x, cov4, out_iter) = match xo {
        Some((x, c)) => (x, c, out_iter),
        None => (xh.clone(), last4, iters),
    };
    Ok(Sol { x, x1: x1.unwrap(), xl: xh, out_iter, iters, converged, steps, chi2, r1, cov4 })
}

// ---- the calibration table of `srif smooth` (its 4th argument)

/// one segment's part of the table: the names of the calibration columns, per row the time and the 2 x columns
/// values (causal, smoothed)
pub struct CalPart {
    pub seg: usize,
    pub names: Vec<String>,
    pub rows: Vec<(f64, Vec<f64>)>,
}
pub struct CalTable {
    pub parts: Vec<CalPart>,
}
/// the table's text: parts after `# segment <k>` lines (none: one part, segment 0), a header `# prev t sub <name>:c
/// <name>:s ...`, rows `prev t sub <values>`
pub fn parse_cal_table(text: &str) -> Result<CalTable, String> {
    let mut parts: Vec<CalPart> = Vec::new();
    let mut seg = 0usize;
    let mut want_head = true;
    for (ln, line) in text.lines().enumerate() {
        let tok: Vec<&str> = line.split_whitespace().collect();
        if tok.is_empty() {
            continue;
        }
        if tok[0] == "#" && tok.get(1) == Some(&"segment") {
            seg = tok.get(2).and_then(|s| s.parse().ok()).ok_or_else(|| format!("line {}: {}", ln + 1, line))?;
            want_head = true;
            continue;
        }
        if tok[0] == "#" && tok.get(1) == Some(&"prev") {
            let names: Vec<String> = tok.iter().skip(4).take_while(|t| !t.starts_with('(')).filter_map(|t| t.strip_suffix(":c")).map(|s| s.to_string()).collect();
            parts.push(CalPart { seg, names, rows: Vec::new() });
            want_head = false;
            continue;
        }
        if tok[0].starts_with('#') {
            continue;
        }
        if want_head {
            return Err(format!("line {}: a row before the header of its part", ln + 1));
        }
        let part = parts.last_mut().unwrap();
        let v: Vec<f64> = tok.iter().map(|t| t.parse::<f64>().unwrap_or(f64::NAN)).collect();
        if v.len() != 3 + 2 * part.names.len() || !v[1].is_finite() {
            return Err(format!("line {}: {} fields, the header has {} columns", ln + 1, v.len(), part.names.len()));
        }
        part.rows.push((v[1], v[3..].to_vec()));
    }
    Ok(CalTable { parts })
}
impl CalTable {
    /// The inertial calibration values (the states of `x.icols`, by name) of segment `seg` at time `t`: per state the
    /// last row at or before t with a value (else the first after); `smoothed`: the smoothed column instead of the
    /// causal one. Also the time of the row taken for the first state, and the states the table does not hold.
    pub fn at(&self, x: &CalX, seg: usize, t: f64, smoothed: bool) -> Result<(CalVals, f64, Vec<String>), String> {
        let part = self.parts.iter().find(|p| p.seg == seg).ok_or_else(|| format!("no part of segment {} in the table", seg))?;
        let mut v = CalVals::default();
        let mut missing = Vec::new();
        let mut t_row = f64::NAN;
        for &(col, j) in &x.icols {
            let name = &x.names[col];
            let q = match part.names.iter().position(|n| n == name) {
                Some(q) => 2 * q + smoothed as usize,
                None => {
                    missing.push(name.clone());
                    continue;
                }
            };
            let ok = |r: &&(f64, Vec<f64>)| r.1[q].is_finite();
            let row = part.rows.iter().filter(|r| r.0 <= t + 1e-6).filter(ok).last().or_else(|| part.rows.iter().find(ok));
            match row {
                Some(r) => {
                    v.imu_add(j, r.1[q] as Real);
                    if t_row.is_nan() {
                        t_row = r.0;
                    }
                }
                None => missing.push(name.clone()),
            }
        }
        Ok((v, t_row, missing))
    }
}

// ---- the trajectory, its segments, the joined output

/// a line of the trajectory: t, p, q (w x y z), v, ba, bg, observations, points, gated, run time; its text while it
/// is unchanged
#[derive(Clone, Debug)]
struct Line {
    t: f64,
    p: V3d,
    q: [f64; 4],
    v: V3d,
    ba: V3d,
    bg: V3d,
    nobs: i64,
    npts: i64,
    ngate: i64,
    total: f64,
    text: Option<String>,
}
impl Line {
    fn parse(s: &str) -> Option<Line> {
        let tok: Vec<&str> = s.split_whitespace().collect();
        if tok.len() != 21 {
            return None;
        }
        let f: Vec<f64> = tok[..17].iter().map(|t| t.parse::<f64>().ok()).collect::<Option<Vec<f64>>>()?;
        let i: Vec<i64> = tok[17..20].iter().map(|t| t.parse::<i64>().ok()).collect::<Option<Vec<i64>>>()?;
        Some(Line {
            t: f[0],
            p: V3d::new(f[1], f[2], f[3]),
            q: [f[4], f[5], f[6], f[7]],
            v: V3d::new(f[8], f[9], f[10]),
            ba: V3d::new(f[11], f[12], f[13]),
            bg: V3d::new(f[14], f[15], f[16]),
            nobs: i[0],
            npts: i[1],
            ngate: i[2],
            total: tok[20].parse().ok()?,
            text: Some(s.to_string()),
        })
    }
    /// the state, its position relative to `p0`
    fn nav(&self, p0: &V3d) -> Nav {
        let rv = |v: &V3d| V3::new(v.x as Real, v.y as Real, v.z as Real);
        Nav { p: rv(&(self.p - p0)), v: rv(&self.v), ba: rv(&self.ba), bg: rv(&self.bg), r: quat_normalized_matrix(&self.q.map(|a| a as Real)) }
    }
    /// the state of a bridge (position relative to `p0`); the counters stay
    fn set(&mut self, x: &Nav, p0: &V3d) {
        self.p = p0 + v3d(&x.p);
        self.q = quat_of(&x.r).map(f64::from);
        self.v = v3d(&x.v);
        self.ba = v3d(&x.ba);
        self.bg = v3d(&x.bg);
        self.text = None;
    }
    /// rotated by `psi` about the vertical around `from` and put at `to`: p -> Rz (p - from) + to, v -> Rz v,
    /// R -> Rz R; the biases (body frame) stay
    fn move_yaw(&mut self, psi: f64, from: &V3d, to: &V3d) {
        let (s, c) = psi.sin_cos();
        let rz = M3d::new(c, -s, 0.0, s, c, 0.0, 0.0, 0.0, 1.0);
        self.p = rz * (self.p - from) + to;
        self.v = rz * self.v;
        let (ch, sh) = ((0.5 * psi).cos(), (0.5 * psi).sin());
        let [w, x, y, z] = self.q;
        self.q = [ch * w - sh * z, ch * x - sh * y, ch * y + sh * x, ch * z + sh * w];
        self.text = None;
    }
    /// as `io::traj_line` writes it
    fn fmt(&self) -> String {
        if let Some(t) = &self.text {
            return format!("{}\n", t);
        }
        format!(
            "{} {} {} {} {} {} {} {} {} {} {} {} {}\n",
            g(self.t, 12),
            row(self.p.as_slice(), 12),
            g(self.q[0], 12),
            g(self.q[1], 12),
            g(self.q[2], 12),
            g(self.q[3], 12),
            row(self.v.as_slice(), 12),
            row(self.ba.as_slice(), 12),
            row(self.bg.as_slice(), 12),
            self.nobs,
            self.npts,
            self.ngate,
            g(self.total, 12)
        )
    }
}

/// a segment of `<trajectory>.seg`: index, times of its first and last kept pose
#[derive(Clone, Copy, Debug)]
struct SegL {
    i: usize,
    t0: f64,
    t1: f64,
}
fn read_segs(path: &str) -> Result<Option<Vec<SegL>>, String> {
    let text = match std::fs::read_to_string(path) {
        Ok(t) => t,
        Err(_) => return Ok(None),
    };
    let mut out = Vec::new();
    for line in text.lines() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let tok: Vec<&str> = line.split_whitespace().collect();
        if tok.len() < 14 {
            return Err(format!("{}: a segment line of {} fields: {}", path, tok.len(), line));
        }
        let i = tok[0].parse().map_err(|_| format!("{}: segment index {}", path, tok[0]))?;
        let (t0, t1) = (tok[2].parse::<f64>().unwrap_or(f64::NAN), tok[4].parse::<f64>().unwrap_or(f64::NAN));
        if t0.is_finite() && t1.is_finite() {
            out.push(SegL { i, t0, t1 });
        } else {
            eprintln!("bridge: segment {} has no kept pose: left out", i);
        }
    }
    Ok(Some(out))
}

/// the index of the value of `ta` (increasing) nearest to t
fn nearest(ta: &[f64], t: f64) -> usize {
    let k = ta.partition_point(|&x| x < t);
    if k == 0 {
        0
    } else if k >= ta.len() {
        ta.len() - 1
    } else if ta[k] - t < t - ta[k - 1] {
        k
    } else {
        k - 1
    }
}

/// the options (environment keys; README.md, "Bridging")
pub struct Opts {
    pub cdelay: f64,
    pub bback: f64,
    pub drop: String,
    pub droplen: f64,
    pub cal: CalMode,
    pub caltab: Option<String>,
    pub smoothed: bool,
    pub iter: usize,
    pub max_iter: usize,
    pub tol: f64,
    pub seg: Option<String>,
}
fn envf(k: &str, d: f64) -> Result<f64, String> {
    match env_str(k) {
        None => Ok(d),
        Some(s) => s.trim().parse::<f64>().map_err(|_| format!("{}={}: not a number", k, s)),
    }
}
impl Opts {
    pub fn from_env() -> Result<Opts, String> {
        let cal = match env_str("BRGCAL").as_deref().map(str::trim) {
            None | Some("interp") => CalMode::Interp,
            Some("hold") => CalMode::Hold,
            Some("off") => CalMode::Off,
            Some(x) => return Err(format!("BRGCAL={}: interp, hold or off", x)),
        };
        let smoothed = match env_str("BRGCALCOL").as_deref().map(str::trim) {
            None | Some("c") => false,
            Some("s") => true,
            Some(x) => return Err(format!("BRGCALCOL={}: c (causal) or s (smoothed)", x)),
        };
        let iter = envf("BRGITER", 20.0)?;
        let max_iter = envf("BRGMAXIT", 20.0)?;
        if !(iter >= 1.0 && max_iter >= 1.0) {
            return Err("BRGITER, BRGMAXIT: at least 1".into());
        }
        let o = Opts {
            cdelay: envf("BRGCDELAY", 15.0)?,
            bback: envf("BRGBBACK", 0.0)?,
            drop: env_str("BRGDROP").unwrap_or_else(|| "auto".into()).trim().to_string(),
            droplen: envf("BRGDROPLEN", 120.0)?,
            cal,
            caltab: env_str("BRGCALTAB").filter(|s| !s.is_empty()),
            smoothed,
            iter: iter as usize,
            max_iter: (max_iter as usize).max(iter as usize),
            tol: envf("BRGTOL", crate::prec!(1e-4, 1e-3))?,
            seg: env_str("BRGSEG").filter(|s| !s.is_empty()),
        };
        if !(o.cdelay >= 0.0 && o.bback >= 0.0 && o.tol > 0.0) {
            return Err("BRGCDELAY, BRGBBACK: not negative; BRGTOL: positive".into());
        }
        Ok(o)
    }
    fn line(&self) -> String {
        format!(
            "BRGCDELAY={} BRGBBACK={} BRGDROP={} BRGDROPLEN={} BRGCAL={} BRGCALTAB={} BRGCALCOL={} BRGITER={} BRGMAXIT={} BRGTOL={}",
            g6(self.cdelay),
            g6(self.bback),
            self.drop,
            g6(self.droplen),
            self.cal.name(),
            self.caltab.as_deref().unwrap_or("-"),
            if self.smoothed { "s" } else { "c" },
            self.iter,
            self.max_iter,
            g6(self.tol)
        )
    }
}

/// what a run of the estimator is built from, as `srif real` builds it (main.rs), without the images and the label
/// maps: the window with the inertial model and the calibration states, the samples of every frame interval, the
/// frame times
pub struct Setup {
    pub e: crate::brk::Brk,
    pub imu: Vec<Vec<Imu>>,
    pub stamp: Vec<f64>,
}
pub fn setup(tracks: &str) -> Result<Setup, i32> {
    let rig = crate::rig::Rig::load(false, std::env::var("RIG").ok().filter(|s| !s.is_empty() && s != "none"))?;
    crate::rig::cal_tokens(&rig);
    let mut g_in = Inertial::new(crate::config::env("GRAVITY", 9.81));
    let r = crate::io::load_rig(&mut g_in, tracks, "-", Some(&rig))?;
    let crate::io::RealRun { d, stamp, all_obs, stamp_s, stamp_f, .. } = r;
    drop(all_obs);
    let mut d = d;
    crate::timing::pre_setup(&mut d, &rig)?;
    let mut e = crate::brk::Brk::new(&d, Config::from_env(), g_in);
    let cal_set = crate::cal::CalSet::from_env()?;
    crate::calx::load_raw(&mut e.w.x, &env_str("CAL").unwrap_or_default(), &stamp_s, &stamp_f)?;
    crate::timing::setup(&mut e, &d, &stamp, &rig, crate::io::read_kb(env_str("PHCAL")))?;
    crate::cal::setup(&mut e, &d, &cal_set, false)?;
    if e.w.x.mean_on {
        eprintln!("bridge: CALMEAN: the calibration table holds deviations from the thermal mean; not supported");
        return Err(1);
    }
    Ok(Setup { e, imu: d.imu, stamp })
}

/// the inertial model in use (printed)
pub fn settings_line(w: &Win) -> String {
    let gg = &w.g;
    let earth = if gg.earth_on {
        format!("gyroscope model rate (world) {:e} {:e} {:e} rad/s, Coriolis vector {:e} {:e} {:e} rad/s, derivatives {}", gg.earth_w.x, gg.earth_w.y, gg.earth_w.z, gg.earth_c.x, gg.earth_c.y, gg.earth_c.z, gg.earth_jac as i32)
    } else {
        "off".to_string()
    };
    let names: Vec<&str> = w.x.icols.iter().map(|&(c, _)| w.x.names[c].as_str()).collect();
    format!(
        "noise densities sa {} m/s2/sqrt(s), sg {} rad/s/sqrt(s); bias walks BAW {} m/s2/sqrt(s), BGW {} rad/s/sqrt(s); bias drift {} {}; gravity {} {} {} m/s2; Earth's rate: {}; pre-integrator: {}; samples: {}; inertial calibration states: {}",
        g(w.sa, 8),
        g(w.sg, 8),
        g(gg.ba_walk, 8),
        g(gg.bg_walk, 8),
        row(gg.ba_rate.as_slice(), 6),
        row(gg.bg_rate.as_slice(), 6),
        g(gg.grav.x, 8),
        g(gg.grav.y, 8),
        g(gg.grav.z, 8),
        earth,
        if crate::pre::on() { "RC (PREINT=1)" } else { "midpoint (nav::predict)" },
        if w.x.raw_on { "raw (IMURAW), cut at the time offsets" } else { "the frame intervals of the tracks file" },
        if names.is_empty() { "none".to_string() } else { names.join(" ") }
    )
}
fn cal_line(w: &Win, v: &CalVals) -> String {
    let s: Vec<String> = w.x.icols.iter().map(|&(c, j)| format!("{} {}", w.x.names[c], g6(v.imu(j)))).collect();
    if s.is_empty() {
        "-".into()
    } else {
        s.join(", ")
    }
}

/// what is written of a bridge
struct BrgRec {
    k: usize,
    tb: f64,
    tc0: f64,
    tc: f64,
    th: f64,
    l0: usize,
    n: usize,
    dh: f64,
    dz: f64,
    yaw: f64,
    sd: [f64; 4],
    corr: [f64; 6],
    chi2: f64,
    resv: f64,
    resg: f64,
    resba: f64,
    resbg: f64,
    replaced: usize,
    replaced_b: usize,
    dropped: Vec<usize>,
    iters: usize,
    out_iter: usize,
    converged: bool,
    d1: [f64; 4],
    tilt: f64,
    dv: f64,
    cal: String,
}

/// chi2 of 11 degrees of freedom exceeded with probability 0.001
const CHI2_11: f64 = 31.26;

pub const BRG_HEAD: &str = "# bridges of a joined trajectory (srif bridge): the gaps between segments estimated with the filter's inertial model, conditioned exactly on both ends
# gap: index; t_b: where the bridge starts (the previous segment's last kept pose t_h, or BRGBBACK seconds before it);
# t_c0: the next segment's first pose; t_c: where the bridge is conditioned (t_c0 + BRGCDELAY); line_first line_last:
# the 0-based lines of the joined trajectory that are bridge-only (the bridge's states, NO observations; line_last <
# line_first: none); n: their count; len_s: t_c0 - t_b; disp_h disp_z: displacement b -> c0 (m); yaw_deg: the rotation
# about the vertical applied to the next segment's own lines; sd_h sd_yaw_deg: posterior standard deviations of the
# placement at c (horizontal position, heading); nis: chi2 of the end conditions at the first iterate (11 degrees of
# freedom: body velocity 3, gravity direction 2, biases 6; large: an end is wrong); res_v (m/s) res_g (deg): the
# first iterate's residuals at c (body velocity, gravity direction); replaced: lines of the next segment between t_c0
# and t_c that keep their observations but carry the bridge's states; dropped: segments of the input left out inside
# the gap (- none); flag: ok, or check (nis >= 31.26, the 0.999 quantile), or noconv (the iterations did not converge);
# then: t_h; replaced_b: lines of the previous segment after t_b that keep their observations but carry the bridge's
# states; iters: iterations made; iter_out: the iterate written (1: the single linearized pass); d1_gap_m d1_gap_deg
# d1_c_m d1_c_deg: largest difference of position and heading between the first iterate and the last one, over the
# bridge's frames before c, and at c; sd_x sd_y sd_z (m) sd_psi_deg and the correlations c_xy c_xz c_xpsi c_yz c_ypsi
# c_zpsi: posterior of the placement at c; tilt_deg dv: what is left at c between the bridge and the moved segment
# (tilt, velocity m/s; zero when converged); res_ba res_bg: the first iterate's bias residuals at c; cal: how the
# inertial calibration states were applied (interp, hold, off; off! when the table had no values for an end)
# gap t_b t_c0 t_c line_first line_last n len_s disp_h disp_z yaw_deg sd_h sd_yaw_deg nis res_v res_g replaced dropped flag t_h replaced_b iters iter_out d1_gap_m d1_gap_deg d1_c_m d1_c_deg sd_x sd_y sd_z sd_psi_deg c_xy c_xz c_xpsi c_yz c_ypsi c_zpsi tilt_deg dv res_ba res_bg cal
";

/// `srif bridge <tracks.txt> <trajectory> <out>`
pub fn main(args: &[String]) -> i32 {
    if args.len() < 5 {
        eprintln!("usage: srif bridge <tracks.txt> <trajectory> <out> (options: BRGCDELAY BRGBBACK BRGDROP BRGDROPLEN BRGCAL BRGCALTAB BRGCALCOL BRGITER BRGMAXIT BRGTOL BRGSEG; README.md)");
        return 2;
    }
    let (tracks, traj, out) = (&args[2], &args[3], &args[4]);
    // the keys of the run's own output files (logs, records): never opened here, so that nothing of the run is
    // overwritten
    let outs: Vec<String> = std::env::vars().map(|(k, _)| k).filter(|k| k.ends_with("LOG") || ["RTS", "FRAMETIMES", "SEMSAVE"].contains(&k.as_str())).collect();
    for k in outs {
        std::env::remove_var(k);
    }
    let o = match Opts::from_env() {
        Ok(o) => o,
        Err(e) => {
            eprintln!("bridge: {}", e);
            return 2;
        }
    };
    match run(tracks, traj, out, &o) {
        Ok(()) => 0,
        Err(c) => c,
    }
}

fn run(tracks: &str, traj: &str, out: &str, o: &Opts) -> Result<(), i32> {
    let fail = |m: String| -> i32 {
        eprintln!("bridge: {}", m);
        1
    };
    let text = std::fs::read_to_string(traj).map_err(|e| fail(format!("cannot read {}: {}", traj, e)))?;
    let mut lines: Vec<Line> = Vec::new();
    for (k, s) in text.lines().enumerate() {
        if s.trim().is_empty() || s.starts_with('#') {
            continue;
        }
        lines.push(Line::parse(s).ok_or_else(|| fail(format!("{}: line {} is not a trajectory line of 21 fields", traj, k + 1)))?);
    }
    let segf = o.seg.clone().unwrap_or_else(|| format!("{}.seg", traj));
    let segs = match read_segs(&segf).map_err(fail)? {
        Some(s) if !s.is_empty() => s,
        _ => vec![SegL { i: 0, t0: lines.first().map_or(0.0, |l| l.t), t1: lines.last().map_or(0.0, |l| l.t) }],
    };
    eprintln!("bridge: {}: {} lines, {} segments ({}); {}", traj, lines.len(), segs.len(), segf, o.line());
    // the segments left out
    let dropped: Vec<usize> = match o.drop.as_str() {
        "auto" => segs.iter().enumerate().filter(|(k, s)| *k > 0 && *k + 1 < segs.len() && s.t1 - s.t0 < o.droplen).map(|(_, s)| s.i).collect(),
        "none" | "" => Vec::new(),
        l => l.split(',').map(|x| x.trim().parse::<usize>().map_err(|_| fail(format!("BRGDROP={}: auto, none or segment indices", l)))).collect::<Result<Vec<usize>, i32>>()?,
    };
    let kept: Vec<SegL> = segs.iter().filter(|s| !dropped.contains(&s.i)).copied().collect();
    let mut a: Vec<Line> = if segs.len() == 1 { lines } else { lines.into_iter().filter(|l| kept.iter().any(|s| l.t >= s.t0 - 1e-6 && l.t <= s.t1 + 1e-6)).collect() };
    let n_in = text.lines().filter(|s| !s.trim().is_empty() && !s.starts_with('#')).count();
    let mut bridges: Vec<BrgRec> = Vec::new();
    let mut joined: Vec<Line> = Vec::new();
    let mut last = 0usize;
    if kept.len() > 1 {
        let mut su = setup(tracks)?;
        eprintln!("bridge: the filter's inertial model: {}", settings_line(&su.e.w));
        let mut mode = o.cal;
        let table = if mode != CalMode::Off && !su.e.w.x.icols.is_empty() {
            match &o.caltab {
                Some(p) => {
                    let t = std::fs::read_to_string(p).map_err(|e| fail(format!("BRGCALTAB {}: {}", p, e)))?;
                    let tab = parse_cal_table(&t).map_err(|e| fail(format!("BRGCALTAB {}: {}", p, e)))?;
                    eprintln!("bridge: calibration table {} ({} parts, column {}), applied: {}", p, tab.parts.len(), if o.smoothed { "smoothed" } else { "causal" }, mode.name());
                    Some(tab)
                }
                None => {
                    eprintln!("bridge: WARNING: BRGCAL={} without a calibration table (BRGCALTAB): the calibration states are not applied (as BRGCAL=off)", mode.name());
                    mode = CalMode::Off;
                    None
                }
            }
        } else {
            if mode != CalMode::Off {
                eprintln!("bridge: the run has no inertial calibration state: nothing to apply");
            }
            None
        };
        let ta: Vec<f64> = a.iter().map(|l| l.t).collect();
        let stamp = su.stamp.clone();
        let frame = |t: f64| -> Result<usize, i32> {
            let f = nearest(&stamp, t);
            if (stamp[f] - t).abs() < 1e-4 {
                Ok(f)
            } else {
                Err(fail(format!("no frame at t {} (nearest {})", g(t, 12), g(stamp[f], 12))))
            }
        };
        let mut prev_ic = 0usize;
        for k in 0..kept.len() - 1 {
            let (s0, s1) = (kept[k], kept[k + 1]);
            let ih = nearest(&ta, s0.t1);
            let is0 = nearest(&ta, s0.t0);
            let ib = if o.bback > 0.0 { nearest(&ta, ta[ih] - o.bback).max(is0).max(prev_ic).min(ih) } else { ih };
            let ic0 = nearest(&ta, s1.t0);
            let tc = (s1.t0 + o.cdelay).min(s1.t1 - 1.0);
            let ic = nearest(&ta, tc).max(ic0);
            // the nodes: b and the previous segment's lines after it, the recording's frames of the gap, the next
            // segment's lines up to c
            let mut nodes: Vec<(usize, f64)> = Vec::new();
            for j in ib..=ih {
                nodes.push((frame(ta[j])?, ta[j]));
            }
            let (g0, g1) = (stamp.partition_point(|&x| x < ta[ih] + 1e-4), stamp.partition_point(|&x| x < ta[ic0] - 1e-4));
            for f in g0..g1.max(g0) {
                nodes.push((f, stamp[f]));
            }
            let ng = g1.saturating_sub(g0);
            for j in ic0..=ic {
                nodes.push((frame(ta[j])?, ta[j]));
            }
            if nodes.windows(2).any(|p| p[1].0 <= p[0].0) {
                return Err(fail(format!("gap {}: the frames of the bridge are not increasing", k)));
            }
            let pb = a[ib].p;
            let xb = a[ib].nav(&pb);
            let xc = a[ic].nav(&a[ic].p);
            // the calibration at b and c
            let (mut vb, mut vc, mut gmode) = (CalVals::default(), CalVals::default(), mode);
            if let Some(tab) = &table {
                let w = &su.e.w;
                let rb = tab.at(&w.x, s0.i, ta[ib], o.smoothed);
                let rc = tab.at(&w.x, s1.i, ta[ic], o.smoothed);
                match (rb, rc) {
                    (Ok((b, tb_, mb)), Ok((c, tc_, mc))) if mb.is_empty() && mc.is_empty() => {
                        if (tb_ - ta[ib]).abs() > 0.5 || (tc_ - ta[ic]).abs() > 0.5 {
                            eprintln!("bridge: gap {}: WARNING: the table's rows taken are {} s (b) and {} s (c) from the ends", k, g6(tb_ - ta[ib]), g6(tc_ - ta[ic]));
                        }
                        vb = b;
                        vc = c;
                    }
                    (rb, rc) => {
                        let why = |r: &Result<(CalVals, f64, Vec<String>), String>| match r {
                            Ok((_, _, m)) if m.is_empty() => "ok".to_string(),
                            Ok((_, _, m)) => format!("no values of {}", m.join(" ")),
                            Err(e) => e.clone(),
                        };
                        eprintln!("bridge: gap {}: WARNING: calibration table: b (segment {}): {}; c (segment {}): {}; this gap without calibration (off)", k, s0.i, why(&rb), s1.i, why(&rc));
                        gmode = CalMode::Off;
                    }
                }
            }
            let iv = intervals(&mut su.e.w, &su.imu, &nodes, &vb, &vc, gmode).map_err(|e| fail(format!("gap {}: {}", k, e)))?;
            let sol = solve(&su.e.w, &xb, &xc, &iv, o.iter, o.max_iter, o.tol).map_err(|e| fail(format!("gap {}: {}", k, e)))?;
            let n = nodes.len() - 1;
            let xn = sol.x[n];
            // placement: Rz(psi) R_c' = R_N
            let (psi, tilt) = best_yaw(&xn.r, &xc.r);
            let psi = f64::from(psi);
            let (sn, cs) = psi.sin_cos();
            let rz = M3d::new(cs, -sn, 0.0, sn, cs, 0.0, 0.0, 0.0, 1.0);
            let dv = (rz * v3d(&xc.v) - v3d(&xn.v)).norm();
            let (p_from, p_to) = (a[ic].p, pb + v3d(&xn.p));
            for l in a[ic0..].iter_mut() {
                l.move_yaw(psi, &p_from, &p_to);
            }
            for j in ib + 1..=ih {
                a[j].set(&sol.x[j - ib], &pb);
            }
            let base = ih - ib + 1 + ng;
            for j in ic0..ic {
                a[j].set(&sol.x[base + j - ic0], &pb);
            }
            joined.extend(a[last..=ih].iter().cloned());
            let l0 = joined.len();
            for m in 0..ng {
                let (f, t) = nodes[ih - ib + 1 + m];
                debug_assert_eq!(f, g0 + m);
                let mut l = Line { t, p: V3d::zeros(), q: [1.0, 0.0, 0.0, 0.0], v: V3d::zeros(), ba: V3d::zeros(), bg: V3d::zeros(), nobs: 0, npts: 0, ngate: 0, total: a[ih].total, text: None };
                l.set(&sol.x[ih - ib + 1 + m], &pb);
                joined.push(l);
            }
            last = ic0;
            prev_ic = ic;
            // the first iterate against the last
            let mut d1 = [0.0f64; 4];
            for q in 1..=n {
                let dp = f64::from((sol.x1[q].p - sol.xl[q].p).norm());
                let dh = f64::from(best_yaw(&sol.x1[q].r, &sol.xl[q].r).0.abs()).to_degrees();
                let o2 = if q == n { 2 } else { 0 };
                d1[o2] = d1[o2].max(dp);
                d1[o2 + 1] = d1[o2 + 1].max(dh);
            }
            let c4 = sol.cov4;
            let sd: [f64; 4] = std::array::from_fn(|i| c4[(i, i)].max(0.0).sqrt());
            let cr = |i: usize, j: usize| if sd[i] > 0.0 && sd[j] > 0.0 { c4[(i, j)] / (sd[i] * sd[j]) } else { f64::NAN };
            // the first iterate's residuals at c: of the forward prediction from b (where the first pass is linearized)
            let z1 = ends_of(&xc);
            let fwd = forward(&su.e.w, &xb, &iv);
            let m0 = misfit(&fwd[n], &z1);
            let d = a[ic0].p - a[ib].p;
            let between: Vec<usize> = segs.iter().filter(|s| dropped.contains(&s.i) && s0.t1 < s.t0 && s.t0 < s1.t0).map(|s| s.i).collect();
            let rec = BrgRec {
                k,
                tb: ta[ib],
                tc0: ta[ic0],
                tc: ta[ic],
                th: ta[ih],
                l0,
                n: ng,
                dh: d.x.hypot(d.y),
                dz: d.z,
                yaw: psi.to_degrees(),
                sd: [sd[0], sd[1], sd[2], sd[3].to_degrees()],
                corr: [cr(0, 1), cr(0, 2), cr(0, 3), cr(1, 2), cr(1, 3), cr(2, 3)],
                chi2: sol.chi2,
                resv: m0[0],
                resg: m0[1].to_degrees(),
                resba: m0[2],
                resbg: m0[3],
                replaced: ic - ic0,
                replaced_b: ih - ib,
                dropped: between,
                iters: sol.iters,
                out_iter: sol.out_iter,
                converged: sol.converged,
                d1,
                tilt: f64::from(tilt).to_degrees(),
                dv,
                cal: format!("{}{}", gmode.name(), if gmode != mode { "!" } else { "" }),
            };
            let fin = misfit(&xn, &z1);
            eprintln!(
                "  gap {}: {} s (b {} = t_h - {} s, c0 {}, c {}), {} bridge-only lines ({}..{}), replaced {} before / {} after; displacement {} m (vertical {}), yaw {} deg; posterior sd at c: x y z {} {} {} m, heading {} deg; chi2 {} (11 dof), first-iterate residuals: v {} m/s, gravity {} deg, ba {}, bg {}; iterations {} ({}; position steps {}), written iterate {}; first iterate against the last: gap {} m {} deg, at c {} m {} deg; at c after the move: tilt {} deg, dv {} m/s; end conditions of the written iterate: v {} m/s, gravity {} deg, ba {}, bg {}; {}",
                k,
                g6(rec.tc0 - rec.tb),
                g(rec.tb, 12),
                g6(rec.th - rec.tb),
                g(rec.tc0, 12),
                g(rec.tc, 12),
                rec.n,
                rec.l0,
                rec.l0 as i64 + rec.n as i64 - 1,
                rec.replaced_b,
                rec.replaced,
                g6(rec.dh),
                g6(rec.dz),
                g6(rec.yaw),
                g6(rec.sd[0]),
                g6(rec.sd[1]),
                g6(rec.sd[2]),
                g6(rec.sd[3]),
                g6(rec.chi2),
                g6(rec.resv),
                g6(rec.resg),
                g6(rec.resba),
                g6(rec.resbg),
                rec.iters,
                if rec.converged { "converged" } else { "NOT converged" },
                sol.steps.iter().map(|s| g(*s, 3)).collect::<Vec<_>>().join(" "),
                rec.out_iter,
                g6(rec.d1[0]),
                g6(rec.d1[1]),
                g6(rec.d1[2]),
                g6(rec.d1[3]),
                g6(rec.tilt),
                g6(rec.dv),
                g6(fin[0]),
                g6(fin[1].to_degrees()),
                g6(fin[2]),
                g6(fin[3]),
                rec.cal
            );
            if gmode != CalMode::Off {
                eprintln!("  gap {}: calibration ({}) at b: {}", k, gmode.name(), cal_line(&su.e.w, &vb));
                eprintln!("  gap {}: calibration ({}) at c: {}", k, gmode.name(), cal_line(&su.e.w, &vc));
            }
            bridges.push(rec);
        }
    }
    joined.extend(a[last..].iter().cloned());
    // written
    let mut s = String::with_capacity(joined.len() * 260);
    for l in &joined {
        s.push_str(&l.fmt());
    }
    std::fs::write(out, s).map_err(|e| fail(format!("cannot write {}: {}", out, e)))?;
    let mut b = String::from(BRG_HEAD);
    b.push_str(&format!("# made by: srif bridge {} {} {} | {}\n", tracks, traj, out, o.line()));
    for r in &bridges {
        let flag = if !r.converged { "noconv" } else if r.chi2 < CHI2_11 { "ok" } else { "check" };
        let dr = if r.dropped.is_empty() { "-".to_string() } else { r.dropped.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",") };
        b.push_str(&format!(
            "{} {:.9} {:.9} {:.9} {} {} {} {:.3} {:.3} {:.3} {:.4} {:.3} {:.4} {:.2} {:.4} {:.4} {} {} {} {:.9} {} {} {} {:.4} {:.4} {:.4} {:.4} {:.4} {:.4} {:.4} {:.5} {:.4} {:.4} {:.4} {:.4} {:.4} {:.4} {:.2e} {:.2e} {:.4e} {:.4e} {}\n",
            r.k,
            r.tb,
            r.tc0,
            r.tc,
            r.l0,
            r.l0 as i64 + r.n as i64 - 1,
            r.n,
            r.tc0 - r.tb,
            r.dh,
            r.dz,
            r.yaw,
            r.sd[0].hypot(r.sd[1]),
            r.sd[3],
            r.chi2,
            r.resv,
            r.resg,
            r.replaced,
            dr,
            flag,
            r.th,
            r.replaced_b,
            r.iters,
            r.out_iter,
            r.d1[0],
            r.d1[1],
            r.d1[2],
            r.d1[3],
            r.sd[0],
            r.sd[1],
            r.sd[2],
            r.sd[3],
            r.corr[0],
            r.corr[1],
            r.corr[2],
            r.corr[3],
            r.corr[4],
            r.corr[5],
            r.tilt,
            r.dv,
            r.resba,
            r.resbg,
            r.cal
        ));
    }
    let bp = format!("{}.brg", out);
    std::fs::write(&bp, b).map_err(|e| fail(format!("cannot write {}: {}", bp, e)))?;
    eprintln!(
        "bridge: {}: {} segments, {} left out{}, {} bridges; lines {} -> {} ({}, {})",
        traj,
        segs.len(),
        dropped.len(),
        if dropped.is_empty() { String::new() } else { format!(" ({})", dropped.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",")) },
        bridges.len(),
        n_in,
        joined.len(),
        out,
        bp
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::restart::Yaw;

    /// a smooth motion with turns: rates and specific forces of a carrier that turns about the vertical and sways,
    /// sampled at 1 kHz, 100 samples per frame (10 Hz); `imu[i]`: from frame i - 1 to frame i
    fn synth(n_fr: usize) -> (Vec<Vec<Imu>>, Vec<f64>) {
        let dt = 1e-3;
        let mut imu = vec![Vec::new()];
        let mut stamp = vec![100.0];
        for i in 1..=n_fr {
            let mut v = Vec::with_capacity(100);
            for s in 0..100 {
                let t = (i - 1) as f64 * 0.1 + (s as f64 + 0.5) * dt;
                let w = V3::new((0.05 * (0.7 * t).sin()) as Real, (0.04 * (0.5 * t).cos()) as Real, (0.5 * (0.3 * t).sin() + 0.1) as Real);
                let a = V3::new((0.4 * (0.9 * t).sin()) as Real, (0.3 * (0.6 * t).cos()) as Real, (9.806 + 0.2 * (1.3 * t).sin()) as Real);
                v.push(Imu { a, w, dt });
            }
            imu.push(v);
            stamp.push(100.0 + 0.1 * i as f64);
        }
        (imu, stamp)
    }
    fn win(sa: Real, sg: Real, earth: bool) -> Win {
        let mut g = Inertial::new(9.806);
        g.ba_walk = 8.6e-4;
        g.bg_walk = 2.2e-5;
        if earth {
            g.earth_on = true;
            g.earth_w = earth_vec(47.0, 0.0).1;
        }
        let mut w = Win::new(&crate::points::Data::default(), Config::from_env(), g);
        w.sa = sa;
        w.sg = sg;
        w
    }
    fn x0() -> Nav {
        Nav { p: V3::zeros(), v: V3::new(1.0, 0.5, 0.0), ba: V3::new(0.02, -0.01, 0.03), bg: V3::new(1e-3, -2e-3, 5e-4), r: exp_r(&V3::new(0.02, -0.03, 0.8)) }
    }
    fn truth(w: &Win, imu: &[Vec<Imu>], n: usize) -> Vec<Nav> {
        let mut x = vec![x0()];
        for k in 1..=n {
            let y = predict(&w.g, &x[k - 1], &imu[k], 0.0, 0.0, None);
            x.push(y);
        }
        x
    }
    fn nodes(stamp: &[f64], n: usize) -> Vec<(usize, f64)> {
        (0..=n).map(|k| (k, stamp[k])).collect()
    }

    /// (a) noise-free samples: the bridge is the true trajectory, and the placement recovers the far world's heading
    /// and translation
    #[test]
    fn bridge_exact_data() {
        let n = 200;
        let (imu, stamp) = synth(n);
        let mut w = win(7.8e-4, 1.7e-4, true);
        let tr = truth(&w, &imu, n);
        let (psi0, t0) = (1.1 as Real, V3::new(30.0, -12.0, 4.0));
        let xc = Yaw::new(psi0, t0).apply(&tr[n]);
        let iv = intervals(&mut w, &imu, &nodes(&stamp, n), &CalVals::default(), &CalVals::default(), CalMode::Interp).unwrap();
        let sol = solve(&w, &tr[0], &xc, &iv, 20, 20, crate::prec!(1e-6, 1e-3)).unwrap();
        assert!(sol.converged);
        let mut worst: f64 = 0.0;
        for k in 0..=n {
            worst = worst.max(f64::from(boxminus(&sol.x[k], &tr[k]).norm()));
        }
        let fw = forward(&w, &tr[0], &iv);
        let mut dmax: f64 = 0.0;
        for k in 0..n {
            let mut q = M15::zeros();
            let f = predict(&w.g, &fw[k], &iv[k].imu, w.sa, w.sg, Some(&mut q));
            dmax = dmax.max(boxminus_d(&fw[k + 1], &f).norm());
        }
        let (r0, _) = resid(&fw[n], &ends_of(&xc));
        eprintln!("exact data: d_k at the forward prediction up to {:e}; z - h there {:?}", dmax, r0.as_slice());
        let ep = (0..=n).map(|k| f64::from((sol.x[k].p - tr[k].p).norm())).fold(0.0, f64::max);
        eprintln!("exact data: largest error {:e} (position {:e} m), iterations {}, chi2 {:e}; end conditions of the forward prediction {:?}; residual {:?}", worst, ep, sol.iters, sol.chi2, misfit(&fw[n], &ends_of(&xc)), sol.r1.as_slice());
        assert!(worst < crate::prec!(1e-8, 1e-3), "{}", worst);
        let (psi, tilt) = best_yaw(&sol.x[n].r, &xc.r);
        let rz = crate::restart::rot_z(psi);
        let tau = sol.x[n].p - rz * xc.p;
        let dpsi = (f64::from(psi + psi0) + std::f64::consts::PI).rem_euclid(2.0 * std::f64::consts::PI) - std::f64::consts::PI;
        assert!(dpsi.abs() < crate::prec!(1e-9, 1e-4), "heading {}", dpsi);
        assert!(f64::from(tilt) < crate::prec!(1e-9, 1e-3));
        assert!(f64::from((tau + rz * t0).norm()) < crate::prec!(1e-8, 1e-3), "translation {:?}", tau);
        // a line moved by the placement: its attitude is Rz R
        let mut l = Line::parse("1 0 0 0 0.9 0.1 -0.2 0.37 1 2 3 0 0 0 0 0 0 5 6 7 8").unwrap();
        let r0 = m3d(&quat_normalized_matrix(&l.q.map(|a| a as Real)));
        l.move_yaw(0.7, &V3d::new(1.0, 2.0, 3.0), &V3d::new(-1.0, 0.0, 0.0));
        let rz = M3d::new(0.7f64.cos(), -0.7f64.sin(), 0.0, 0.7f64.sin(), 0.7f64.cos(), 0.0, 0.0, 0.0, 1.0);
        let nq = (l.q.iter().map(|a| a * a).sum::<f64>()).sqrt();
        let r1 = m3d(&quat_matrix(&l.q.map(|a| (a / nq) as Real)));
        assert!((r1 - rz * r0).norm() < crate::prec!(1e-12, 1e-5));
        assert!((l.p - V3d::new(-1.0, 0.0, 0.0) - rz * V3d::new(-1.0, -2.0, -3.0)).norm() < 1e-12);
    }

    /// (b) samples with white noise of the model's densities: after convergence the end conditions hold exactly, and
    /// the bridge is closer to the truth than the forward integration from b
    #[test]
    fn bridge_noisy_data() {
        let n = 200;
        let (imu, stamp) = synth(n);
        let (sa, sg) = (7.8e-4, 1.7e-4);
        let mut w = win(sa, sg, false);
        let tr = truth(&w, &imu, n);
        let (mut e_br, mut e_fw) = (0.0f64, 0.0f64);
        for seed in 1..=6 {
            let mut rng = crate::rng::Rng::new(seed);
            let noisy: Vec<Vec<Imu>> = imu
                .iter()
                .map(|f| {
                    f.iter()
                        .map(|m| {
                            let s = (1.0 / m.dt).sqrt() as Real;
                            Imu { a: m.a + rng.normal3() * (sa * s), w: m.w + rng.normal3() * (sg * s), dt: m.dt }
                        })
                        .collect()
                })
                .collect();
            let iv = intervals(&mut w, &noisy, &nodes(&stamp, n), &CalVals::default(), &CalVals::default(), CalMode::Off).unwrap();
            let sol = solve(&w, &tr[0], &tr[n], &iv, 20, 20, crate::prec!(1e-6, 1e-3)).unwrap();
            assert!(sol.converged, "seed {}: steps {:?}", seed, sol.steps);
            let mis = misfit(&sol.x[n], &ends_of(&tr[n]));
            assert!(mis[0] < crate::prec!(1e-9, 1e-4) && mis[1] < crate::prec!(1e-9, 1e-4) && mis[2] < crate::prec!(1e-12, 1e-5) && mis[3] < crate::prec!(1e-12, 1e-6), "seed {}: end conditions {:?}", seed, mis);
            assert!(boxminus(&sol.x[0], &tr[0]).norm() == 0.0);
            let fw = forward(&w, &tr[0], &iv);
            let (mut b, mut f) = (0.0f64, 0.0f64);
            for k in 0..=n {
                b += f64::from((sol.x[k].p - tr[k].p).norm_squared());
                f += f64::from((fw[k].p - tr[k].p).norm_squared());
            }
            let mid = n / 2;
            eprintln!("seed {}: rms position error bridge {:.4} m forward {:.4} m; mid-gap {:.4} against {:.4}; chi2 {:.2}, iterations {}", seed, (b / n as f64).sqrt(), (f / n as f64).sqrt(), (sol.x[mid].p - tr[mid].p).norm(), (fw[mid].p - tr[mid].p).norm(), sol.chi2, sol.iters);
            e_br += f64::from((sol.x[mid].p - tr[mid].p).norm_squared());
            e_fw += f64::from((fw[mid].p - tr[mid].p).norm_squared());
        }
        assert!(e_br < e_fw, "mid-gap: bridge {} forward {}", e_br.sqrt(), e_fw.sqrt());
    }

    /// (c) one pass equals the conditional mean of the same linear-Gaussian problem by dense algebra: x = T w - T d,
    /// w ~ N(0, blockdiag Q), conditioned on H x_N = z - h(xh_N); at the forward prediction and at a perturbed
    /// trajectory (d not zero)
    #[test]
    fn bridge_pass_against_dense() {
        let n = 6;
        let (imu0, stamp) = synth(n);
        let imu: Vec<Vec<Imu>> = imu0.iter().map(|f| f.iter().step_by(10).map(|m| Imu { dt: 1e-2, ..*m }).collect()).collect();
        let mut w = win(5e-3, 2e-3, true);
        let tr = truth(&w, &imu, n);
        let xc = Yaw::new(0.3, V3::new(1.0, 2.0, 3.0)).apply(&boxplus(&tr[n], &[0.0, 0.0, 0.0, 0.01, -0.02, 0.005, 0.05, -0.02, 0.03, 1e-3, 2e-3, -1e-3, 1e-4, -2e-4, 3e-4]));
        let iv = intervals(&mut w, &imu, &nodes(&stamp, n), &CalVals::default(), &CalVals::default(), CalMode::Off).unwrap();
        let z = ends_of(&xc);
        let mut rng = crate::rng::Rng::new(7);
        for perturbed in [false, true] {
            let mut xh = forward(&w, &tr[0], &iv);
            if perturbed {
                for x in xh.iter_mut().skip(1) {
                    let d: [Real; 15] = std::array::from_fn(|i| rng.n() * if i < 3 { 0.05 } else if i < 6 { 0.01 } else if i < 9 { 0.02 } else { 1e-3 });
                    *x = boxplus(x, &d);
                }
            }
            let ps = pass(&w, &xh, &iv, &z).unwrap();
            // dense: Phi, Q, d per interval
            let (mut phi, mut q, mut dd) = (Vec::new(), Vec::new(), Vec::new());
            for k in 0..n {
                let mut c = M15::zeros();
                let f = predict(&w.g, &xh[k], &iv[k].imu, w.sa, w.sg, Some(&mut c));
                phi.push(d15(&transition(&w.g, &xh[k], &iv[k].imu, None)));
                q.push(d15(&c));
                dd.push(boxminus_d(&xh[k + 1], &f));
            }
            let nn = 15 * n;
            let mut t = nalgebra::DMatrix::<f64>::zeros(nn, nn);
            for i in 0..n {
                // block (i, j): x_{i+1} from w_j, j <= i: Phi_i ... Phi_{j+1}
                let mut acc = M15d::identity();
                for j in (0..=i).rev() {
                    t.view_mut((15 * i, 15 * j), (15, 15)).copy_from(&acc);
                    acc *= phi[j];
                }
            }
            let mut qb = nalgebra::DMatrix::<f64>::zeros(nn, nn);
            let mut dv = nalgebra::DVector::<f64>::zeros(nn);
            for k in 0..n {
                qb.view_mut((15 * k, 15 * k), (15, 15)).copy_from(&q[k]);
                dv.rows_mut(15 * k, 15).copy_from(&dd[k]);
            }
            let mu = -(&t * &dv);
            let sig = &t * &qb * t.transpose();
            let (r0, h) = resid(&xh[n], &z);
            let mut am = nalgebra::DMatrix::<f64>::zeros(11, nn);
            am.view_mut((0, 15 * (n - 1)), (11, 15)).copy_from(&h);
            let y = nalgebra::DVector::<f64>::from_column_slice(r0.as_slice());
            let s = &am * &sig * am.transpose();
            let innov = y - &am * &mu;
            let ex = &mu + &sig * am.transpose() * s.clone().lu().solve(&innov).unwrap();
            let mut worst: f64 = 0.0;
            let mut scale: f64 = 0.0;
            for k in 1..=n {
                let a = ex.rows(15 * (k - 1), 15);
                worst = worst.max((a - ps.delta[k]).norm());
                scale = scale.max(a.norm());
            }
            let chi2 = innov.dot(&s.lu().solve(&innov).unwrap());
            eprintln!("pass against dense (perturbed {}): largest difference {:e} of corrections up to {:e}; chi2 {} against {}", perturbed, worst, scale, ps.chi2, chi2);
            assert!(worst < crate::prec!(1e-9, 1e-3) * scale.max(1.0), "{} {}", worst, scale);
            assert!((chi2 - ps.chi2).abs() < crate::prec!(1e-8, 1e-2) * chi2.max(1.0));
            assert!(ps.delta[0].norm() == 0.0);
        }
    }

    /// (d) samples distorted by a gyroscope matrix that changes linearly in time across the gap: `interp` takes it
    /// out (the bridge is the truth), `hold` does not
    #[test]
    fn bridge_calibration_interpolated() {
        let n = 100;
        let (imu, stamp) = synth(n);
        let mut w = win(7.8e-4, 1.7e-4, false);
        w.x.cal_gm = 0;
        w.x.icols = (0..9).map(|j| (j, j)).collect();
        w.x.names = (0..9).map(|j| format!("g{}{}", j / 3, j % 3)).collect();
        let tr = truth(&w, &imu, n);
        let mut vb = CalVals::default();
        let mut vc = CalVals::default();
        vb.dg = M3::new(1.5e-3, -0.4e-3, 0.3e-3, 0.2e-3, 1.2e-3, -0.5e-3, 0.3e-3, 0.1e-3, -0.8e-3);
        vc.dg = M3::new(-1.0e-3, 0.6e-3, -0.2e-3, -0.3e-3, 3.0e-3, 0.4e-3, -0.6e-3, 0.5e-3, 1.4e-3);
        // the raw samples: the matrix of each frame interval is the one at its middle
        let (t0, t1) = (stamp[0], stamp[n]);
        let raw: Vec<Vec<Imu>> = (0..=n)
            .map(|i| {
                if i == 0 {
                    return Vec::new();
                }
                let s = (0.5 * (stamp[i - 1] + stamp[i]) - t0) / (t1 - t0);
                let dg = lerp_cal(&w.x, &vb, &vc, s).dg;
                let inv = (M3::identity() + dg).try_inverse().unwrap();
                imu[i].iter().map(|m| Imu { w: inv * m.w, ..*m }).collect()
            })
            .collect();
        let mut err = [0.0f64; 2];
        for (e, mode) in err.iter_mut().zip([CalMode::Interp, CalMode::Hold]) {
            let iv = intervals(&mut w, &raw, &nodes(&stamp, n), &vb, &vc, mode).unwrap();
            let sol = solve(&w, &tr[0], &tr[n], &iv, 20, 20, crate::prec!(1e-6, 1e-3)).unwrap();
            for k in 0..=n {
                *e = e.max(f64::from((sol.x[k].p - tr[k].p).norm()));
            }
        }
        // off with no state: the samples as given
        let iv = intervals(&mut w, &raw, &nodes(&stamp, n), &vb, &vc, CalMode::Off).unwrap();
        assert!(iv[3].imu.iter().zip(&raw[4]).all(|(a, b)| a.w == b.w && a.a == b.a));
        eprintln!("gyroscope matrix across the gap: largest position error interp {:e} m, hold {:e} m", err[0], err[1]);
        assert!(err[0] < crate::prec!(1e-8, 1e-3), "{}", err[0]);
        assert!(err[1] > 1e-3 && err[1] > 10.0 * err[0], "{}", err[1]);
    }

    #[test]
    fn bridge_cal_table() {
        let txt = "# segment 0\n# prev t sub g00:c g00:s i0.f:c i0.f:s   (RTSCAL 0; entries)\n10 1.0 0 0.001 0.002 0.5 0.5\n11 1.1 0 0.003 0.004 nan nan\n# segment 2\n# prev t sub g00:c g00:s   (RTSCAL 0)\n50 5.0 0 -0.001 -0.002\n";
        let tab = parse_cal_table(txt).unwrap();
        assert_eq!(tab.parts.len(), 2);
        let mut x = CalX::default();
        x.cal_gm = 0;
        x.icols = (0..9).map(|j| (j, j)).collect();
        x.names = (0..9).map(|j| format!("g{}{}", j / 3, j % 3)).collect();
        let (v, t, miss) = tab.at(&x, 0, 1.05, false).unwrap();
        assert_eq!((t, v.dg[(0, 0)] as f64), (1.0, 0.001 as Real as f64));
        assert_eq!(miss.len(), 8);
        let (v, _, _) = tab.at(&x, 0, 2.0, true).unwrap();
        assert_eq!(v.dg[(0, 0)] as f64, 0.004 as Real as f64);
        let (v, _, _) = tab.at(&x, 2, 0.0, false).unwrap();
        assert_eq!(v.dg[(0, 0)] as f64, -0.001 as Real as f64);
        assert!(tab.at(&x, 1, 0.0, false).is_err());
    }
}
