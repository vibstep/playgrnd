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
//! **The barometer** (BRGBARO=<file> of lines `t pressure_Pa ...`): the height change from b to c of the standard
//! atmosphere, of the median pressures within BRGBAROWIN seconds of each end. The bridge is first solved without it
//! (its vertical displacement p_N.z - p_0.z, the world's z being up, and that displacement's posterior standard
//! deviation give the test: the innovation in standard deviations); then, unless BRGBAROUSE=0, once more with the
//! terminal measurement extended by one noisy row, p_N.z - p_0.z = dz_baro with standard deviation BRGBAROSD
//! (S = H P_N H' + R, R zero for the 11 exact rows); that solve gives the placement and the states.
//!
//! **Retries** (BRGCHI2, BRGRETRY): a solve whose nis exceeds BRGCHI2, or whose barometer's test is at least
//! BRGBAROFLAG standard deviations, is inconsistent (an end state is wrong, typically the previous segment's last
//! seconds); the gap is then solved again with b earlier and c later by the tries of BRGRETRY in order (`choose`), and
//! the first consistent one is used for everything; none: the base, flagged `fail`.
//!
//! **Segments left out** (BRGDROP=auto): the leading ones, a first segment shorter than BRGDROPLEAD (it ended within
//! the filter's start phase, the calibration's hold and opening, and has not settled) with the following ones that are
//! shorter than BRGDROPLEAD too, up to the first segment of at least BRGDROPLEAD; the joined trajectory then begins with
//! that segment as the input places it. Then the inner ones: after the first kept segment and before the last, shorter
//! than BRGDROPLEN.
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

/// The barometric condition of a bridge (BRGBARO): the vertical displacement from b to c, p_N.z - p_0.z (the world's z
/// is up: gravity is (0, 0, -g)), measured as `dz` with variance `var`; one more, noisy, row of the terminal
/// measurement
#[derive(Clone, Copy, Debug)]
pub struct Baro {
    pub dz: f64,
    pub var: f64,
}

/// one pass of the smoother at the trajectory `xh`
pub struct Pass {
    /// the correction of every state (error coordinates)
    pub delta: Vec<V15d>,
    /// r' S^-1 r (with the barometric row: of all 12 rows), and r = z - h(xh_N) - H m_N of the 11 end conditions
    pub chi2: f64,
    pub r: V11,
    /// the barometric row's r (NaN without it)
    pub rb: f64,
    /// the posterior covariance at c (error coordinates at xh_N) and of the placement: position (3) and heading
    /// (rotation about the world's vertical)
    pub pplus: M15d,
    pub cov4: M4d,
}

/// The terminal measurement of the smoother: rows H (D x 15) with z - h(xh_N) = `r0`, at the forward pass's m_N, P_N;
/// all rows exact except the last with variance `var_last` (S = H P_N H' + R, R zero but that one). Returns lambda_N,
/// r' S^-1 r, r and the posterior P_N - P_N H' S^-1 H P_N.
fn terminal<const D: usize>(h: &SMatrix<f64, D, 15>, r0: &SVector<f64, D>, var_last: Option<f64>, mn: &V15d, pn: &M15d) -> Result<(V15d, f64, SVector<f64, D>, M15d), String> {
    let r = r0 - h * mn;
    let s = h * pn * h.transpose();
    let mut s = 0.5 * (s + s.transpose());
    if let Some(v) = var_last {
        s[(D - 1, D - 1)] += v;
    }
    let ch = match s.cholesky() {
        Some(c) => c,
        None => return Err("the covariance of the end conditions at c is not positive definite (no noise or no bias walk?)".into()),
    };
    let sir = ch.solve(&r);
    let chi2 = r.dot(&sir);
    let lam: V15d = h.transpose() * sir;
    let hp = h * pn;
    let pplus = pn - hp.transpose() * ch.solve(&hp);
    Ok((lam, chi2, r, pplus))
}

pub fn pass(w: &Win, xh: &[Nav], iv: &[Interval], z: &Ends) -> Result<Pass, String> {
    pass_b(w, xh, iv, z, None)
}
/// `pass` with the barometric row (`baro`) appended to the 11 end conditions
pub fn pass_b(w: &Win, xh: &[Nav], iv: &[Interval], z: &Ends, baro: Option<Baro>) -> Result<Pass, String> {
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
    let (mut lam, chi2, r, rb, pplus) = match baro {
        None => {
            let (lam, chi2, r, pplus) = terminal::<11>(&h, &r0, None, &m[n], &p[n])?;
            (lam, chi2, r, f64::NAN, pplus)
        }
        Some(b) => {
            // the 12th row: dz - (p_N.z - p_0.z); x_0 is exact (P_0 = 0, delta_0 = 0), so the row's H is the z
            // position at N alone
            let mut h12 = SMatrix::<f64, 12, 15>::zeros();
            h12.fixed_rows_mut::<11>(0).copy_from(&h);
            h12[(11, 2)] = 1.0;
            let mut r12 = SVector::<f64, 12>::zeros();
            r12.fixed_rows_mut::<11>(0).copy_from(&r0);
            r12[11] = b.dz - (f64::from(xh[n].p.z) - f64::from(xh[0].p.z));
            let (lam, chi2, r, pplus) = terminal::<12>(&h12, &r12, Some(b.var), &m[n], &p[n])?;
            (lam, chi2, r.fixed_rows::<11>(0).into_owned(), r[11], pplus)
        }
    };
    let mut delta = vec![V15d::zeros(); n + 1];
    delta[n] = m[n] + p[n] * lam;
    for k in (0..n).rev() {
        lam = phi[k].transpose() * lam;
        delta[k] = m[k] + p[k] * lam;
    }
    let rn = m3d(&xh[n].r);
    let mut j = SMatrix::<f64, 4, 15>::zeros();
    for a in 0..3 {
        j[(a, a)] = 1.0;
        j[(3, 3 + a)] = rn[(2, a)];
    }
    let cov4 = j * pplus * j.transpose();
    Ok(Pass { delta, chi2, r, rb, pplus, cov4 })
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
    solve_b(w, xb, xc, iv, out_iter, max_iter, tol, None)
}
/// `solve` with the barometric condition `baro`: the terminal measurement of every pass extended by its row
#[allow(clippy::too_many_arguments)]
pub fn solve_b(w: &Win, xb: &Nav, xc: &Nav, iv: &[Interval], out_iter: usize, max_iter: usize, tol: f64, baro: Option<Baro>) -> Result<Sol, String> {
    let z = ends_of(xc);
    let mut xh = forward(w, xb, iv);
    let (mut x1, mut xo): (Option<Vec<Nav>>, Option<(Vec<Nav>, M4d)>) = (None, None);
    let (mut chi2, mut r1) = (f64::NAN, V11::zeros());
    let mut steps = Vec::new();
    let mut converged = false;
    let mut last4 = M4d::zeros();
    let out_iter = out_iter.max(1);
    for it in 1..=max_iter.max(1) {
        let ps = pass_b(w, &xh, iv, &z, baro)?;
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

/// The segments left out (`BRGDROP`; their indices `i`, in order) and, of them, the leading ones: the run's first
/// segments up to the first one kept (nothing before them to tie them to: neither they nor the gap after them are
/// written). `auto`: the leading rule, then the inner rule. Leading: a first segment shorter than `droplead` (one
/// that ended within the filter's start phase, the calibration's hold and opening, has not settled), with the
/// segments after it that are shorter than `droplead` too, up to the first one of at least `droplead`, which is then
/// the first kept segment (the last segment is never left out by this rule; `droplead` 0: no leading rule; when no
/// segment reaches `droplead` all are kept by it, and the note says so). Inner: the segments after the first kept
/// one, before the last, shorter than `droplen`. Without a leading segment left out this is the inner rule alone.
fn left_out(segs: &[SegL], drop: &str, droplen: f64, droplead: f64) -> Result<(Vec<usize>, Vec<usize>, Option<String>), String> {
    let len = |s: &SegL| s.t1 - s.t0;
    let mut note = None;
    let dropped: Vec<usize> = match drop {
        "auto" => {
            let lead = if droplead > 0.0 && segs.len() > 1 && len(&segs[0]) < droplead {
                match segs.iter().position(|s| len(s) >= droplead) {
                    Some(q) => q,
                    None => {
                        let c: Vec<String> = segs.iter().map(|s| format!("{} ({} s)", s.i, g6(len(s)))).collect();
                        note = Some(format!("BRGDROP=auto: the leading candidates are segments {}; none reaches BRGDROPLEAD={} s, so the leading rule keeps them all", c.join(", "), g6(droplead)));
                        0
                    }
                }
            } else {
                0
            };
            segs.iter().enumerate().filter(|(k, s)| *k < lead || (*k > lead && *k + 1 < segs.len() && len(s) < droplen)).map(|(_, s)| s.i).collect()
        }
        "none" | "" => Vec::new(),
        l => l.split(',').map(|x| x.trim().parse::<usize>().map_err(|_| format!("BRGDROP={}: auto, none or segment indices", l))).collect::<Result<Vec<usize>, String>>()?,
    };
    let leading: Vec<usize> = segs.iter().take_while(|s| dropped.contains(&s.i)).map(|s| s.i).collect();
    Ok((dropped, leading, note))
}

/// the lines of the kept segments (all of them when the trajectory has one segment)
fn kept_lines(lines: Vec<Line>, n_segs: usize, kept: &[SegL]) -> Vec<Line> {
    if n_segs == 1 {
        lines
    } else {
        lines.into_iter().filter(|l| kept.iter().any(|s| l.t >= s.t0 - 1e-6 && l.t <= s.t1 + 1e-6)).collect()
    }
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

// ---- the barometer (BRGBARO)

/// the barometer file: lines `t_s pressure_Pa [temperature ...]` (t on the clock of the frames), sorted by time
pub fn read_baro(text: &str) -> Result<Vec<(f64, f64)>, String> {
    let mut v = Vec::new();
    for (ln, line) in text.lines().enumerate() {
        let tok: Vec<&str> = line.split_whitespace().collect();
        if tok.is_empty() || tok[0].starts_with('#') {
            continue;
        }
        let f = |i: usize| tok.get(i).and_then(|s| s.parse::<f64>().ok()).filter(|x| x.is_finite());
        match (f(0), f(1)) {
            (Some(t), Some(p)) => v.push((t, p)),
            _ => return Err(format!("line {}: not `t pressure`: {}", ln + 1, line)),
        }
    }
    v.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(v)
}
/// the height of the standard atmosphere at pressure p (Pa), m (only differences are used)
pub fn baro_alt(p: f64) -> f64 {
    44330.0 * (1.0 - (p / 101325.0).powf(0.1903))
}
/// the fewest samples a window needs
pub const BARO_MIN: usize = 10;
/// The barometric height at t: of the median pressure of the samples within `win` seconds either side (the raw
/// pressure has pulses of a second or two); None when fewer than BARO_MIN samples lie there. Also the count.
pub fn baro_height(tab: &[(f64, f64)], t: f64, win: f64) -> (Option<f64>, usize) {
    let (i0, i1) = (tab.partition_point(|s| s.0 < t - win), tab.partition_point(|s| s.0 <= t + win));
    let mut p: Vec<f64> = tab[i0..i1.max(i0)].iter().map(|s| s.1).collect();
    let n = p.len();
    if n < BARO_MIN {
        return (None, n);
    }
    p.sort_by(|a, b| a.total_cmp(b));
    let med = if n % 2 == 1 { p[n / 2] } else { 0.5 * (p[n / 2 - 1] + p[n / 2]) };
    (Some(baro_alt(med)), n)
}

/// the options (environment keys; README.md, "Bridging")
pub struct Opts {
    pub cdelay: f64,
    pub bback: f64,
    pub drop: String,
    pub droplen: f64,
    /// (BRGDROPLEAD) leading segments shorter than this are left out (0: never)
    pub droplead: f64,
    pub cal: CalMode,
    pub caltab: Option<String>,
    pub smoothed: bool,
    pub iter: usize,
    pub max_iter: usize,
    pub tol: f64,
    pub seg: Option<String>,
    /// the barometer file (BRGBARO), its standard deviation of the height change (BRGBAROSD, m), the half-width of the
    /// median's window (BRGBAROWIN, s), applied or test only (BRGBAROUSE), the flag threshold (BRGBAROFLAG, standard
    /// deviations)
    pub baro: Option<String>,
    pub baro_sd: f64,
    pub baro_win: f64,
    pub baro_use: bool,
    pub baro_flag: f64,
    /// (BRGCHI2) the nis above which a solve is inconsistent (0: no test, no tries); (BRGRETRY) the tries of an
    /// inconsistent bridge: seconds added to BRGBBACK and to BRGCDELAY
    pub chi2max: f64,
    pub retry: Vec<(f64, f64)>,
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
            droplead: envf("BRGDROPLEAD", 60.0)?,
            cal,
            caltab: env_str("BRGCALTAB").filter(|s| !s.is_empty()),
            smoothed,
            iter: iter as usize,
            max_iter: (max_iter as usize).max(iter as usize),
            tol: envf("BRGTOL", crate::prec!(1e-4, 1e-3))?,
            seg: env_str("BRGSEG").filter(|s| !s.is_empty()),
            baro: env_str("BRGBARO").filter(|s| !s.is_empty()),
            baro_sd: envf("BRGBAROSD", 1.0)?,
            baro_win: envf("BRGBAROWIN", 2.0)?,
            baro_use: match env_str("BRGBAROUSE").as_deref().map(str::trim) {
                None | Some("1") => true,
                Some("0") => false,
                Some(x) => return Err(format!("BRGBAROUSE={}: 1 (applied) or 0 (test only)", x)),
            },
            baro_flag: envf("BRGBAROFLAG", 5.0)?,
            chi2max: envf("BRGCHI2", 400.0)?,
            retry: parse_retry(&env_str("BRGRETRY").unwrap_or_else(|| "3,6,9,12".into()))?,
        };
        if !(o.cdelay >= 0.0 && o.bback >= 0.0 && o.droplead >= 0.0 && o.tol > 0.0) {
            return Err("BRGCDELAY, BRGBBACK, BRGDROPLEAD: not negative; BRGTOL: positive".into());
        }
        if !(o.baro_sd > 0.0 && o.baro_win > 0.0 && o.baro_flag > 0.0) {
            return Err("BRGBAROSD, BRGBAROWIN, BRGBAROFLAG: positive".into());
        }
        if !(o.chi2max >= 0.0) {
            return Err("BRGCHI2: not negative (0: no retries)".into());
        }
        Ok(o)
    }
    fn line(&self) -> String {
        let baro = match &self.baro {
            // (nothing without a barometer file: the line as before)
            None => String::new(),
            Some(f) => format!(" BRGBARO={} BRGBAROSD={} BRGBAROWIN={} BRGBAROUSE={} BRGBAROFLAG={}", f, g6(self.baro_sd), g6(self.baro_win), self.baro_use as i32, g6(self.baro_flag)),
        };
        self.line0() + &baro
    }
    fn line0(&self) -> String {
        format!(
            "BRGCDELAY={} BRGBBACK={} BRGDROP={} BRGDROPLEN={} BRGDROPLEAD={} BRGCAL={} BRGCALTAB={} BRGCALCOL={} BRGITER={} BRGMAXIT={} BRGTOL={} BRGCHI2={} BRGRETRY={}",
            g6(self.cdelay),
            g6(self.bback),
            self.drop,
            g6(self.droplen),
            g6(self.droplead),
            self.cal.name(),
            self.caltab.as_deref().unwrap_or("-"),
            if self.smoothed { "s" } else { "c" },
            self.iter,
            self.max_iter,
            g6(self.tol),
            g6(self.chi2max),
            retry_str(&self.retry)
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
    baro: BaroRec,
    /// the retries: solves made (1: the base only), the seconds added to BRGBBACK and BRGCDELAY by the solve used, the
    /// base's nis and barometer test (NaN: none), the word `fail` (the solve used is inconsistent)
    tries: usize,
    retry_back: f64,
    retry_delay: f64,
    nis_base: f64,
    baro_base: f64,
    fail: bool,
}

/// what is written of the barometer's part of a bridge
struct BaroRec {
    /// `-` (no file), `few` (too few samples at an end), `test` (BRGBAROUSE=0), `used`
    state: &'static str,
    /// the barometric height change b -> c, the bridge's vertical displacement b -> c and its standard deviation
    /// (the solve without the barometer), the innovation, the innovation in standard deviations
    dz: f64,
    dz_bridge: f64,
    sd_z0: f64,
    innov: f64,
    innov_sd: f64,
}

/// chi2 of 11 degrees of freedom exceeded with probability 0.001
const CHI2_11: f64 = 31.26;

// ---- the retries of an inconsistent bridge (BRGCHI2, BRGRETRY)

/// what the decision sees of one solve of a gap (the base or a try)
#[derive(Clone, Copy, Debug)]
pub struct Test {
    /// chi2 of the 11 end conditions at the first iterate
    pub nis: f64,
    /// the barometer's innovation in standard deviations, when its test was made (a file, enough samples at both ends)
    pub baro_sd: Option<f64>,
}
/// a solve is inconsistent when its nis exceeds `chi2max` or the barometer disagrees by at least `baro_flag` standard
/// deviations; `chi2max` 0: never (the retries off)
pub fn inconsistent(t: &Test, chi2max: f64, baro_flag: f64) -> bool {
    chi2max > 0.0 && (t.nis > chi2max || t.baro_sd.is_some_and(|s| s.abs() >= baro_flag))
}
/// The solve of a gap that is used, of the solves in the order made (the base first, then the tries; None: a try that
/// could not be made): the first consistent one; none: the base, with the word `fail` for the flag
pub fn choose(c: &[Option<Test>], chi2max: f64, baro_flag: f64) -> (usize, Option<&'static str>) {
    match c.iter().position(|t| t.as_ref().is_some_and(|t| !inconsistent(t, chi2max, baro_flag))) {
        Some(i) => (i, None),
        None => (0, Some("fail")),
    }
}
/// BRGRETRY: the tries, comma-separated, each `back` or `back:delay` (seconds added to BRGBBACK and to BRGCDELAY; not
/// negative, not both zero); `none` or empty: no tries
pub fn parse_retry(s: &str) -> Result<Vec<(f64, f64)>, String> {
    let s = s.trim();
    if s.is_empty() || s == "none" {
        return Ok(Vec::new());
    }
    let num = |x: Option<&str>| x.map(str::trim).and_then(|x| x.parse::<f64>().ok()).filter(|x| x.is_finite() && *x >= 0.0);
    s.split(',')
        .map(|e| {
            let mut it = e.trim().splitn(2, ':');
            let back = num(it.next());
            let delay = match it.next() {
                None => Some(0.0),
                d => num(d),
            };
            match (back, delay) {
                (Some(b), Some(d)) if b > 0.0 || d > 0.0 => Ok((b, d)),
                _ => Err(format!("BRGRETRY={}: the try `{}` is not `back` or `back:delay` (seconds, not negative, not both zero; `none`: no tries)", s, e.trim())),
            }
        })
        .collect()
}
/// the tries as BRGRETRY writes them
fn retry_str(r: &[(f64, f64)]) -> String {
    if r.is_empty() {
        return "none".into();
    }
    r.iter().map(|&(b, d)| if d > 0.0 { format!("{}:{}", g6(b), g6(d)) } else { g6(b) }).collect::<Vec<_>>().join(",")
}

/// one solve of a gap (the base, or a try that moves b back by `back` and c on by `delay` seconds): its ends (line
/// indices `ib`, `ic`), the bridge's frames, the calibration, the intervals, the solve without the barometer and the
/// barometer's test (with its condition when it is to be applied)
struct Variant {
    back: f64,
    delay: f64,
    ib: usize,
    ic: usize,
    nodes: Vec<(usize, f64)>,
    xb: Nav,
    xc: Nav,
    pb: V3d,
    vb: CalVals,
    vc: CalVals,
    gmode: CalMode,
    iv: Vec<Interval>,
    sol0: Sol,
    br: BaroRec,
    bline: String,
    bcond: Option<Baro>,
}
impl Variant {
    fn test(&self) -> Test {
        Test { nis: self.sol0.chi2, baro_sd: Some(self.br.innov_sd).filter(|x| x.is_finite()) }
    }
}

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
# inertial calibration states were applied (interp, hold, off; off! when the table had no values for an end);
# the barometer (BRGBARO): baro_dz: its height change t_b -> t_c (m, of the median pressures within BRGBAROWIN s);
# bridge_dz: the bridge's vertical displacement b -> c without the barometer; baro_innov: baro_dz - bridge_dz;
# baro_innov_sd: baro_innov / sqrt(sd_z0^2 + BRGBAROSD^2); baro: used (a condition of the bridge, sd BRGBAROSD), test
# (BRGBAROUSE=0: not applied), few (too few samples at an end: not applied), - (no file); sd_z0: sd_z without the
# barometer (sd_z: with it when used); the word baro in flag: |baro_innov_sd| >= BRGBAROFLAG. With BRGBARO the
# placement, the trajectory and every column but nis come from the solve with the barometer when it is used;
# the retries (BRGCHI2, BRGRETRY): a solve is inconsistent when nis > BRGCHI2 or |baro_innov_sd| >= BRGBAROFLAG; an
# inconsistent base is solved again with b moved back and c moved on by the tries, and the first consistent try is
# used (every column above, t_b and replaced_b included, is of the solve used; the word fail in flag: none consistent,
# the base used); tries: solves made (1: the base only); retry_back retry_delay: seconds added to BRGBBACK and to
# BRGCDELAY by the solve used (0 0: the base); nis_base baro_base: nis and baro_innov_sd of the base (- without the
# barometer's test)
# gap t_b t_c0 t_c line_first line_last n len_s disp_h disp_z yaw_deg sd_h sd_yaw_deg nis res_v res_g replaced dropped flag t_h replaced_b iters iter_out d1_gap_m d1_gap_deg d1_c_m d1_c_deg sd_x sd_y sd_z sd_psi_deg c_xy c_xz c_xpsi c_yz c_ypsi c_zpsi tilt_deg dv res_ba res_bg cal baro_dz bridge_dz baro_innov baro_innov_sd baro sd_z0 tries retry_back retry_delay nis_base baro_base
";

/// `srif bridge <tracks.txt> <trajectory> <out>`
pub fn main(args: &[String]) -> i32 {
    if args.len() < 5 {
        eprintln!("usage: srif bridge <tracks.txt> <trajectory> <out> (options: BRGCDELAY BRGBBACK BRGDROP BRGDROPLEN BRGDROPLEAD BRGCAL BRGCALTAB BRGCALCOL BRGITER BRGMAXIT BRGTOL BRGSEG BRGBARO BRGBAROSD BRGBAROWIN BRGBAROUSE BRGBAROFLAG BRGCHI2 BRGRETRY; README.md)");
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
    run_with(tracks, traj, out, o, &mut || setup(tracks))
}
/// `run` with the setup made by `mk` (when there is a gap to bridge)
fn run_with(tracks: &str, traj: &str, out: &str, o: &Opts, mk: &mut dyn FnMut() -> Result<Setup, i32>) -> Result<(), i32> {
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
    let (dropped, leading, note) = left_out(&segs, &o.drop, o.droplen, o.droplead).map_err(fail)?;
    if let Some(m) = note {
        eprintln!("bridge: {}", m);
    }
    let kept: Vec<SegL> = segs.iter().filter(|s| !dropped.contains(&s.i)).copied().collect();
    // the leading segments left out: the joined trajectory begins with the first kept segment, in its own world
    let lead_line = match (leading.is_empty(), kept.first()) {
        (false, Some(k0)) => {
            let nl = lines.iter().filter(|l| l.t < k0.t0 - 1e-6).count();
            let sl = &segs[..leading.len()];
            let m = format!("leading segments left out: {} (t {} .. {}), {} lines not written", leading.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(","), g(sl[0].t0, 12), g(sl[sl.len() - 1].t1, 12), nl);
            eprintln!("bridge: {}; the joined trajectory begins with segment {} (t {}), as placed in the input", m, k0.i, g(k0.t0, 12));
            Some(m)
        }
        _ => None,
    };
    let mut a: Vec<Line> = kept_lines(lines, segs.len(), &kept);
    let n_in = text.lines().filter(|s| !s.trim().is_empty() && !s.starts_with('#')).count();
    // the barometer
    let baro_tab = match &o.baro {
        None => None,
        Some(p) => {
            let t = std::fs::read_to_string(p).map_err(|e| fail(format!("BRGBARO {}: {}", p, e)))?;
            let v = read_baro(&t).map_err(|e| fail(format!("BRGBARO {}: {}", p, e)))?;
            eprintln!(
                "bridge: barometer {}: {} samples (t {} .. {}); height change of the median pressures within {} s of the ends, sd {} m, {}",
                p,
                v.len(),
                v.first().map_or(f64::NAN, |s| s.0),
                v.last().map_or(f64::NAN, |s| s.0),
                g6(o.baro_win),
                g6(o.baro_sd),
                if o.baro_use { "applied" } else { "test only (BRGBAROUSE=0)" }
            );
            Some(v)
        }
    };
    let mut bridges: Vec<BrgRec> = Vec::new();
    let mut joined: Vec<Line> = Vec::new();
    let mut last = 0usize;
    if kept.len() > 1 {
        let mut su = mk()?;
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
        let frame = |t: f64| -> Result<usize, String> {
            let f = nearest(&stamp, t);
            if (stamp[f] - t).abs() < 1e-4 {
                Ok(f)
            } else {
                Err(format!("no frame at t {} (nearest {})", g(t, 12), g(stamp[f], 12)))
            }
        };
        let mut prev_ic = 0usize;
        for k in 0..kept.len() - 1 {
            let (s0, s1) = (kept[k], kept[k + 1]);
            let ih = nearest(&ta, s0.t1);
            let is0 = nearest(&ta, s0.t0);
            let ic0 = nearest(&ta, s1.t0);
            // the recording's frames of the gap
            let (g0, g1) = (stamp.partition_point(|&x| x < ta[ih] + 1e-4), stamp.partition_point(|&x| x < ta[ic0] - 1e-4));
            let ng = g1.saturating_sub(g0);
            // the next bridge's start as its base places it (a try's c must not pass it)
            let ibn = if k + 2 < kept.len() {
                let ihn = nearest(&ta, s1.t1);
                Some(if o.bback > 0.0 { nearest(&ta, ta[ihn] - o.bback).max(ic0).min(ihn) } else { ihn })
            } else {
                None
            };
            // why a try cannot be made (None: it can)
            let why_not = |back: f64, delay: f64| -> Option<String> {
                if back > 0.0 {
                    let tb = ta[ih] - (o.bback + back);
                    if tb < s0.t0 + 1.0 {
                        return Some(format!("b at t {} would fall before the previous segment's first pose + 1 s (t {})", g(tb, 12), g(s0.t0 + 1.0, 12)));
                    }
                    if k > 0 && tb < ta[prev_ic] {
                        return Some(format!("b at t {} would fall before the previous bridge's conditioning pose (t {})", g(tb, 12), g(ta[prev_ic], 12)));
                    }
                }
                if delay > 0.0 {
                    let tc = s1.t0 + o.cdelay + delay;
                    if tc > s1.t1 {
                        return Some(format!("c at t {} would fall beyond the next segment's last pose (t {})", g(tc, 12), g(s1.t1, 12)));
                    }
                    if let Some(j) = ibn {
                        if nearest(&ta, tc).max(ic0) > j {
                            return Some(format!("c at t {} would fall beyond the next bridge's start (t {})", g(tc, 12), g(ta[j], 12)));
                        }
                    }
                }
                None
            };
            // one solve of the gap: b moved back by `back`, c on by `delay` seconds (the base: 0, 0)
            let mut variant = |back: f64, delay: f64| -> Result<Variant, String> {
                let label = if back > 0.0 || delay > 0.0 { format!(" (try back {} s, delay {} s)", g6(back), g6(delay)) } else { String::new() };
                let bb = o.bback + back;
                let ib = if bb > 0.0 { nearest(&ta, ta[ih] - bb).max(is0).max(prev_ic).min(ih) } else { ih };
                let tc = if delay > 0.0 { s1.t0 + o.cdelay + delay } else { (s1.t0 + o.cdelay).min(s1.t1 - 1.0) };
                let ic = nearest(&ta, tc).max(ic0);
                // the nodes: b and the previous segment's lines after it, the recording's frames of the gap, the
                // next segment's lines up to c
                let mut nodes: Vec<(usize, f64)> = Vec::new();
                for j in ib..=ih {
                    nodes.push((frame(ta[j])?, ta[j]));
                }
                for f in g0..g1.max(g0) {
                    nodes.push((f, stamp[f]));
                }
                for j in ic0..=ic {
                    nodes.push((frame(ta[j])?, ta[j]));
                }
                if nodes.windows(2).any(|p| p[1].0 <= p[0].0) {
                    return Err("the frames of the bridge are not increasing".into());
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
                                eprintln!("bridge: gap {}{}: WARNING: the table's rows taken are {} s (b) and {} s (c) from the ends", k, label, g6(tb_ - ta[ib]), g6(tc_ - ta[ic]));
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
                            eprintln!("bridge: gap {}{}: WARNING: calibration table: b (segment {}): {}; c (segment {}): {}; this gap without calibration (off)", k, label, s0.i, why(&rb), s1.i, why(&rc));
                            gmode = CalMode::Off;
                        }
                    }
                }
                let iv = intervals(&mut su.e.w, &su.imu, &nodes, &vb, &vc, gmode)?;
                let n = nodes.len() - 1;
                // the solve without the barometer: nis, and the barometer's test
                let sol0 = solve(&su.e.w, &xb, &xc, &iv, o.iter, o.max_iter, o.tol)?;
                let mut br = BaroRec { state: "-", dz: f64::NAN, dz_bridge: f64::NAN, sd_z0: f64::NAN, innov: f64::NAN, innov_sd: f64::NAN };
                let mut bline = String::new();
                let mut bcond = None;
                if let Some(tab) = &baro_tab {
                    let ((hb, nb), (hc, nc)) = (baro_height(tab, ta[ib], o.baro_win), baro_height(tab, ta[ic], o.baro_win));
                    br.dz_bridge = f64::from(sol0.x[n].p.z) - f64::from(sol0.x[0].p.z);
                    br.sd_z0 = sol0.cov4[(2, 2)].max(0.0).sqrt();
                    if let (Some(hb), Some(hc)) = (hb, hc) {
                        br.dz = hc - hb;
                        br.innov = br.dz - br.dz_bridge;
                        br.innov_sd = br.innov / (br.sd_z0 * br.sd_z0 + o.baro_sd * o.baro_sd).sqrt();
                        br.state = if o.baro_use { "used" } else { "test" };
                        if o.baro_use {
                            bcond = Some(Baro { dz: br.dz, var: o.baro_sd * o.baro_sd });
                        }
                    } else {
                        br.state = "few";
                    }
                    bline = format!(
                        "barometer ({}): samples within {} s of b {}, of c {}; height change b -> c {} m, the bridge's {} m (sd {} m), innovation {} m = {} sd",
                        br.state,
                        g6(o.baro_win),
                        nb,
                        nc,
                        g6(br.dz),
                        g6(br.dz_bridge),
                        g6(br.sd_z0),
                        g6(br.innov),
                        g6(br.innov_sd)
                    );
                }
                Ok(Variant { back, delay, ib, ic, nodes, xb, xc, pb, vb, vc, gmode, iv, sol0, br, bline, bcond })
            };
            // the base; when it is inconsistent, the tries in order up to the first consistent one
            let base = variant(0.0, 0.0).map_err(|e| fail(format!("gap {}: {}", k, e)))?;
            let tb0 = base.test();
            let mut tests = vec![Some(tb0)];
            let mut made: Vec<Result<Variant, String>> = vec![Ok(base)];
            if inconsistent(&tb0, o.chi2max, o.baro_flag) {
                for &(back, delay) in &o.retry {
                    let v = match why_not(back, delay) {
                        Some(w) => Err(format!("skipped: {}", w)),
                        None => variant(back, delay).map_err(|e| format!("skipped: the solve failed: {}", e)),
                    };
                    let t = v.as_ref().ok().map(Variant::test);
                    tests.push(t);
                    made.push(v);
                    if t.is_some_and(|t| !inconsistent(&t, o.chi2max, o.baro_flag)) {
                        break;
                    }
                }
            }
            let (used, fail_w) = choose(&tests, o.chi2max, o.baro_flag);
            let n_solves = tests.iter().filter(|t| t.is_some()).count();
            if fail_w.is_some() || made.len() > 1 {
                let items: Vec<String> = made
                    .iter()
                    .enumerate()
                    .map(|(i, v)| {
                        let who = if i == 0 { "base".to_string() } else { format!("try {}", i) };
                        let (back, delay) = if i == 0 { (0.0, 0.0) } else { o.retry[i - 1] };
                        match v {
                            Err(e) => format!("{} (back {} s, delay {} s): {}", who, g6(back), g6(delay), e),
                            Ok(v) => {
                                let t = v.test();
                                format!(
                                    "{} (back {} s, delay {} s; b {}, c {}): nis {}, barometer {}: {}",
                                    who,
                                    g6(back),
                                    g6(delay),
                                    g(ta[v.ib], 12),
                                    g(ta[v.ic], 12),
                                    g6(t.nis),
                                    t.baro_sd.map_or("-".to_string(), |x| format!("{} sd", g6(x))),
                                    if inconsistent(&t, o.chi2max, o.baro_flag) { "inconsistent" } else { "consistent" }
                                )
                            }
                        }
                    })
                    .collect();
                let what = match (used, fail_w) {
                    (_, Some(_)) if o.retry.is_empty() => "the base (no tries, BRGRETRY=none; flag fail)".to_string(),
                    (_, Some(_)) => "the base (no try consistent; flag fail)".to_string(),
                    (i, None) => format!("try {}", i),
                };
                eprintln!("  gap {}: retry (BRGCHI2 {}, BRGBAROFLAG {}): {}; used: {}", k, g6(o.chi2max), g6(o.baro_flag), items.join("; "), what);
            }
            let Variant { back: rback, delay: rdelay, ib, ic, nodes, xb, xc, pb, vb, vc, gmode, iv, sol0, br, mut bline, bcond } = match made.swap_remove(used) {
                Ok(v) => v,
                Err(_) => unreachable!("the solve used was made"),
            };
            drop(made);
            let n = nodes.len() - 1;
            let (nis, xn0) = (sol0.chi2, sol0.x[n]);
            let sol = match bcond {
                None => sol0,
                Some(b) => solve_b(&su.e.w, &xb, &xc, &iv, o.iter, o.max_iter, o.tol, Some(b)).map_err(|e| fail(format!("gap {} (with the barometer): {}", k, e)))?,
            };
            let xn = sol.x[n];
            if bcond.is_some() {
                let dp = v3d(&(xn.p - xn0.p));
                bline += &format!(
                    "; applied: vertical displacement b -> c {} m (sd {} m), the placement at c moved by {} m horizontally, {} m vertically, {} deg in heading; iterations {} ({})",
                    g6(f64::from(xn.p.z) - f64::from(sol.x[0].p.z)),
                    g6(sol.cov4[(2, 2)].max(0.0).sqrt()),
                    g6(dp.x.hypot(dp.y)),
                    g6(dp.z),
                    g6(f64::from(best_yaw(&xn.r, &xn0.r).0).to_degrees()),
                    sol.iters,
                    if sol.converged { "converged" } else { "NOT converged" }
                );
            }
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
                chi2: nis,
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
                baro: br,
                tries: n_solves,
                retry_back: rback,
                retry_delay: rdelay,
                nis_base: tb0.nis,
                baro_base: tb0.baro_sd.unwrap_or(f64::NAN),
                fail: fail_w.is_some(),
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
            if !bline.is_empty() {
                eprintln!("  gap {}: {}", k, bline);
            }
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
    if let Some(m) = &lead_line {
        b.push_str(&format!("# {}\n", m));
    }
    for r in &bridges {
        let flag0 = if !r.converged { "noconv" } else if r.chi2 < CHI2_11 { "ok" } else { "check" };
        let flag = match r.baro.innov_sd.abs() >= o.baro_flag {
            false => flag0.to_string(),
            true if flag0 == "ok" => "baro".to_string(),
            true => format!("{},baro", flag0),
        };
        // the word fail: the solve used is inconsistent (in place of ok, as baro)
        let flag = match (r.fail, flag.as_str()) {
            (false, _) => flag,
            (true, "ok") => "fail".to_string(),
            (true, _) => format!("{},fail", flag),
        };
        let dr = if r.dropped.is_empty() { "-".to_string() } else { r.dropped.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",") };
        // the barometer's columns: `-` where there is no value
        let num = |x: f64, p: usize| if x.is_finite() { format!("{:.*}", p, x) } else { "-".to_string() };
        let bz = &r.baro;
        let bcols = format!("{} {} {} {} {} {}", num(bz.dz, 3), num(bz.dz_bridge, 3), num(bz.innov, 3), num(bz.innov_sd, 2), bz.state, num(bz.sd_z0, 4));
        b.push_str(&format!(
            "{} {:.9} {:.9} {:.9} {} {} {} {:.3} {:.3} {:.3} {:.4} {:.3} {:.4} {:.2} {:.4} {:.4} {} {} {} {:.9} {} {} {} {:.4} {:.4} {:.4} {:.4} {:.4} {:.4} {:.4} {:.5} {:.4} {:.4} {:.4} {:.4} {:.4} {:.4} {:.2e} {:.2e} {:.4e} {:.4e} {} {} {} {} {} {:.2} {}\n",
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
            r.cal,
            bcols,
            r.tries,
            g6(r.retry_back),
            g6(r.retry_delay),
            r.nis_base,
            num(r.baro_base, 2)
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
    /// trajectory (d not zero); also with the barometric row (the measurement extended by e_z' x_N with variance R)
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
        let bar = Baro { dz: f64::from(tr[n].p.z - tr[0].p.z) + 0.7, var: 0.3 };
        for (perturbed, baro) in [(false, None), (true, None), (false, Some(bar)), (true, Some(bar))] {
            let mut xh = forward(&w, &tr[0], &iv);
            if perturbed {
                for x in xh.iter_mut().skip(1) {
                    let d: [Real; 15] = std::array::from_fn(|i| rng.n() * if i < 3 { 0.05 } else if i < 6 { 0.01 } else if i < 9 { 0.02 } else { 1e-3 });
                    *x = boxplus(x, &d);
                }
            }
            let ps = pass_b(&w, &xh, &iv, &z, baro).unwrap();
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
            let nm = if baro.is_some() { 12 } else { 11 };
            let mut am = nalgebra::DMatrix::<f64>::zeros(nm, nn);
            am.view_mut((0, 15 * (n - 1)), (11, 15)).copy_from(&h);
            let mut y = nalgebra::DVector::<f64>::zeros(nm);
            y.rows_mut(0, 11).copy_from(&r0);
            let mut s = &am * &sig * am.transpose();
            if let Some(b) = baro {
                am[(11, 15 * (n - 1) + 2)] = 1.0;
                y[11] = b.dz - f64::from(xh[n].p.z - xh[0].p.z);
                s = &am * &sig * am.transpose();
                s[(11, 11)] += b.var;
            }
            let innov = y - &am * &mu;
            let ex = &mu + &sig * am.transpose() * s.clone().lu().solve(&innov).unwrap();
            let mut worst: f64 = 0.0;
            let mut scale: f64 = 0.0;
            for k in 1..=n {
                let a = ex.rows(15 * (k - 1), 15);
                worst = worst.max((a - ps.delta[k]).norm());
                scale = scale.max(a.norm());
            }
            let chi2 = innov.dot(&s.clone().lu().solve(&innov).unwrap());
            eprintln!("pass against dense (perturbed {}, barometric row {}): largest difference {:e} of corrections up to {:e}; chi2 {} against {}", perturbed, baro.is_some(), worst, scale, ps.chi2, chi2);
            if baro.is_some() {
                // the posterior of the placement: the dense conditional covariance of x_N
                let k = 15 * (n - 1);
                let sn = sig.view((k, k), (15, 15)).into_owned();
                let an = am.columns(k, 15).into_owned();
                let post = &sn - &sn * an.transpose() * s.clone().lu().solve(&(&an * &sn)).unwrap();
                let dp = (0..15).flat_map(|i| (0..15).map(move |j| (i, j))).map(|(i, j)| (post[(i, j)] - ps.pplus[(i, j)]).abs()).fold(0.0, f64::max);
                eprintln!("  posterior at c against dense: largest difference {:e} (sd_z {})", dp, ps.cov4[(2, 2)].sqrt());
                assert!(dp < crate::prec!(1e-9, 1e-4) * post.amax().max(1.0), "{}", dp);
            }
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
        let txt = "# segment 0\n# prev t sub g00:c g00:s i0.f:c i0.f:s   (entries of dense_delta: c causal (stored at the step), s smoothed)\n10 1.0 0 0.001 0.002 0.5 0.5\n11 1.1 0 0.003 0.004 nan nan\n# segment 2\n# prev t sub g00:c g00:s   (entries)\n50 5.0 0 -0.001 -0.002\n";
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

    /// (e) the barometric row on noise-free samples: a consistent height change does not move the bridge; an offset
    /// moves the vertical placement by the Kalman gain sd_z^2 / (sd_z^2 + R) times the innovation (first order) and
    /// leaves the 11 end conditions exact; a very large R gives the bridge without the barometer
    #[test]
    fn bridge_baro_condition() {
        let n = 200;
        let (imu, stamp) = synth(n);
        let mut w = win(7.8e-4, 1.7e-4, true);
        let tr = truth(&w, &imu, n);
        let xc = Yaw::new(0.4, V3::new(-7.0, 3.0, 2.5)).apply(&tr[n]);
        let iv = intervals(&mut w, &imu, &nodes(&stamp, n), &CalVals::default(), &CalVals::default(), CalMode::Off).unwrap();
        let tol = crate::prec!(1e-7, 1e-3);
        let sol0 = solve(&w, &tr[0], &xc, &iv, 20, 20, tol).unwrap();
        let dz = f64::from(tr[n].p.z - tr[0].p.z);
        let sd0 = sol0.cov4[(2, 2)].sqrt();
        let worst = |a: &Sol, b: &Sol| (0..=n).map(|k| f64::from(boxminus(&a.x[k], &b.x[k]).norm())).fold(0.0, f64::max);
        // consistent
        let solc = solve_b(&w, &tr[0], &xc, &iv, 20, 20, tol, Some(Baro { dz, var: 1.0 })).unwrap();
        let dc = worst(&solc, &sol0);
        // an offset of three standard deviations, R = sd_z^2 (gain 1/2)
        let (off, r) = (3.0 * sd0, sd0 * sd0);
        let solo = solve_b(&w, &tr[0], &xc, &iv, 20, 20, tol, Some(Baro { dz: dz + off, var: r })).unwrap();
        let shift = f64::from(solo.x[n].p.z - sol0.x[n].p.z);
        let want = sd0 * sd0 / (sd0 * sd0 + r) * off;
        let dh = f64::from((solo.x[n].p - sol0.x[n].p).xy().norm());
        let mis = misfit(&solo.x[n], &ends_of(&xc));
        // a very large R
        let soll = solve_b(&w, &tr[0], &xc, &iv, 20, 20, tol, Some(Baro { dz: dz + 100.0, var: 1e12 })).unwrap();
        let dl = worst(&soll, &sol0);
        eprintln!(
            "barometric row: sd_z without {:.4e} m; consistent: largest change {:e}; offset {:.4e} m: vertical shift {:.6e} m against the gain's {:.6e} (relative {:.2e}), horizontal {:.2e} m, sd_z after {:.4e} against {:.4e}, end conditions {:?}, iterations {}; R = 1e12: largest change {:e}",
            sd0,
            dc,
            off,
            shift,
            want,
            (shift - want).abs() / want,
            dh,
            solo.cov4[(2, 2)].sqrt(),
            (sd0 * sd0 * r / (sd0 * sd0 + r)).sqrt(),
            mis,
            solo.iters,
            dl
        );
        assert!(solc.converged && solo.converged && soll.converged);
        assert!(dc < crate::prec!(1e-8, 1e-3), "{}", dc);
        assert!((shift - want).abs() < crate::prec!(1e-2, 5e-2) * want, "{} {}", shift, want);
        assert!(mis[0] < crate::prec!(1e-9, 1e-4) && mis[1] < crate::prec!(1e-9, 1e-4) && mis[2] < crate::prec!(1e-12, 1e-5) && mis[3] < crate::prec!(1e-12, 1e-6), "end conditions {:?}", mis);
        assert!((solo.cov4[(2, 2)] - sd0 * sd0 * r / (sd0 * sd0 + r)).abs() < crate::prec!(1e-2, 5e-2) * sd0 * sd0);
        assert!(dl < crate::prec!(1e-8, 1e-3), "{}", dl);
    }

    /// the barometric height: the median of the window (robust to a pulse), its count, too few samples
    #[test]
    fn bridge_baro_height() {
        let txt = "# t p T\n".to_string() + &(0..100).map(|i| format!("{} {} 20.0\n", 10.0 + 0.1 * i as f64, if i == 52 { 99000.0 } else { 97000.0 + i as f64 })).collect::<String>();
        let tab = read_baro(&txt).unwrap();
        assert_eq!(tab.len(), 100);
        // t 15 +- 1: samples 40 .. 60 (21), the pulse at 52 is not the median
        let (h, n) = baro_height(&tab, 15.0, 1.0 + 1e-9);
        assert_eq!(n, 21);
        assert!((h.unwrap() - baro_alt(97050.0)).abs() < 1e-9);
        // 10 samples (even count): the mean of the middle two
        let (h, n) = baro_height(&tab, 10.0, 0.9 + 1e-9);
        assert_eq!(n, 10);
        assert!((h.unwrap() - baro_alt(97004.5)).abs() < 1e-9);
        assert_eq!(baro_height(&tab, 10.0, 0.8 + 1e-9), (None, 9));
        assert_eq!(baro_height(&tab, 50.0, 2.0).1, 0);
        // a metre is about 12 Pa near the ground
        let dzp = baro_alt(101325.0 - 12.0) - baro_alt(101325.0);
        assert!(dzp > 0.95 && dzp < 1.05, "{}", dzp);
        assert!(read_baro("1 x\n").is_err());
    }

    fn seg(i: usize, t0: f64, t1: f64) -> SegL {
        SegL { i, t0, t1 }
    }
    fn tline(t: f64) -> String {
        format!("{} {} 0 0 1 0 0 0 0 0 0 0 0 0 0 0 0 5 6 0 {}", g(t, 12), t, t)
    }

    /// leading segments: a first segment shorter than BRGDROPLEAD is left out with the gap after it, the output begins
    /// with the first kept segment's lines unchanged; a first segment of at least BRGDROPLEAD (though shorter than
    /// BRGDROPLEN) changes nothing: the inner rule alone, as before the leading rule
    #[test]
    fn bridge_leading_segments() {
        let (len, lead_len) = (120.0, 60.0);
        // three segments, the first 17 s long
        let segs = vec![seg(0, 10.0, 27.0), seg(1, 33.0, 400.0), seg(2, 420.0, 900.0)];
        let (d, lead, note) = left_out(&segs, "auto", len, lead_len).unwrap();
        assert_eq!((d, lead.clone(), note), (vec![0], vec![0], None));
        // BRGDROPLEAD=0: no leading rule
        assert_eq!(left_out(&segs, "auto", len, 0.0).unwrap(), (vec![], vec![], None));
        // a first segment above BRGDROPLEAD (87 s) and a short second one: the second is inner, as before
        let segs5 = vec![seg(0, 10.0, 97.0), seg(1, 100.0, 140.0), seg(2, 150.0, 900.0)];
        assert_eq!(left_out(&segs5, "auto", len, lead_len).unwrap(), (vec![1], vec![], None));
        // a short first one, then one of 90 s (at least BRGDROPLEAD, below BRGDROPLEN): that one is the first kept
        // segment, not an inner one (nothing kept before it)
        let segs6 = vec![seg(0, 10.0, 27.0), seg(1, 30.0, 120.0), seg(2, 130.0, 900.0)];
        assert_eq!(left_out(&segs6, "auto", len, lead_len).unwrap(), (vec![0], vec![0], None));
        let lines: Vec<Line> = (0..=900).map(|k| Line::parse(&tline(10.0 + k as f64)).unwrap()).collect();
        let kept: Vec<SegL> = segs.iter().filter(|s| !lead.contains(&s.i)).copied().collect();
        let a = kept_lines(lines.clone(), segs.len(), &kept);
        assert_eq!(a[0].t, 33.0);
        assert_eq!(a.len(), (400 - 33 + 1) + (900 - 420 + 1));
        assert!(a.iter().all(|l| l.fmt() == format!("{}\n", tline(l.t))));
        // the long first segment: today's rule (the short inner ones only)
        let segs2 = vec![seg(0, 10.0, 300.0), seg(1, 310.0, 330.0), seg(2, 340.0, 900.0)];
        assert_eq!(left_out(&segs2, "auto", len, lead_len).unwrap(), (vec![1], vec![], None));
        assert_eq!(left_out(&segs, "none", len, lead_len).unwrap(), (vec![], vec![], None));
        // a short first one followed by a short second one (40 s): both leading candidates, left out up to the first
        // segment of at least BRGDROPLEAD; the inner rule after it (segment 3); an explicit list naming segment 0
        let segs3 = vec![seg(0, 10.0, 27.0), seg(1, 30.0, 70.0), seg(2, 95.0, 400.0), seg(3, 410.0, 420.0), seg(4, 430.0, 900.0)];
        assert_eq!(left_out(&segs3, "auto", len, lead_len).unwrap(), (vec![0, 1, 3], vec![0, 1], None));
        assert_eq!(left_out(&segs3, "0,3", len, lead_len).unwrap(), (vec![0, 3], vec![0], None));
        // none reaches BRGDROPLEAD: all kept by the leading rule, with a note
        let segs4 = vec![seg(0, 10.0, 27.0), seg(1, 30.0, 50.0)];
        let (d, lead, note) = left_out(&segs4, "auto", len, lead_len).unwrap();
        assert!(d.is_empty() && lead.is_empty() && note.is_some());
        // the whole run on two segments (no bridge: nothing is set up): the output is the second segment's lines
        // (files next to the test binary, in the build's target directory)
        let dir = std::env::current_exe().unwrap().parent().unwrap().join(format!("srif_bridge_lead_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let tp = dir.join("traj.txt");
        let txt: String = (0..=390).map(|k| tline(10.0 + k as f64) + "\n").filter(|l| {
            let t: f64 = l.split_whitespace().next().unwrap().parse().unwrap();
            t <= 27.0 || t >= 33.0
        }).collect();
        std::fs::write(&tp, &txt).unwrap();
        let segtxt = "# seg ...\n0 0 10 17 27 0 0 0 0 - 18 0 0 lost 20 6 6 points\n1 23 33 390 400 1 0 0 0 0 368 0 0 end - - - -\n";
        std::fs::write(dir.join("traj.txt.seg"), segtxt).unwrap();
        let out = dir.join("joined.txt");
        let o = Opts { cdelay: 15.0, bback: 0.0, drop: "auto".into(), droplen: len, droplead: lead_len, cal: CalMode::Off, caltab: None, smoothed: false, iter: 20, max_iter: 20, tol: 1e-4, seg: None, baro: None, baro_sd: 1.0, baro_win: 2.0, baro_use: true, baro_flag: 5.0, chi2max: 400.0, retry: vec![(3.0, 0.0)] };
        run("unused", tp.to_str().unwrap(), out.to_str().unwrap(), &o).unwrap();
        let got = std::fs::read_to_string(&out).unwrap();
        let want: String = txt.lines().filter(|l| l.split_whitespace().next().unwrap().parse::<f64>().unwrap() >= 33.0).map(|l| format!("{}\n", l)).collect();
        assert_eq!(got, want);
        let brg = std::fs::read_to_string(dir.join("joined.txt.brg")).unwrap();
        assert!(brg.contains("# leading segments left out: 0 (t 10 .. 27), 18 lines not written\n"), "{}", brg);
        assert!(brg.lines().all(|l| l.starts_with('#')));
        // the long first segment (two segments, nothing left out) would need the bridge: its rule is checked above
        for f in ["traj.txt", "traj.txt.seg", "joined.txt", "joined.txt.brg"] {
            let _ = std::fs::remove_file(dir.join(f));
        }
        let _ = std::fs::remove_dir(&dir);
    }

    /// the retries' decision (`choose`) and the parsing of BRGRETRY
    #[test]
    fn bridge_retry_choice() {
        let t = |nis: f64, b: Option<f64>| Some(Test { nis, baro_sd: b });
        let (c, f) = (400.0, 5.0);
        // the base consistent: the base, no word
        assert_eq!(choose(&[t(120.0, Some(-2.0))], c, f), (0, None));
        // the first try consistent
        assert_eq!(choose(&[t(900.0, None), t(80.0, None)], c, f), (1, None));
        // the third try consistent, the second skipped
        assert_eq!(choose(&[t(900.0, Some(1.0)), t(500.0, Some(1.0)), None, t(60.0, Some(-4.9))], c, f), (3, None));
        // none consistent: the base, fail
        assert_eq!(choose(&[t(900.0, None), t(800.0, None), None, t(410.0, Some(0.0))], c, f), (0, Some("fail")));
        // inconsistent by the barometer alone
        let b = Test { nis: 114.0, baro_sd: Some(-6.8) };
        assert!(inconsistent(&b, c, f));
        assert_eq!(choose(&[Some(b), t(93.0, Some(-2.3))], c, f), (1, None));
        assert_eq!(choose(&[Some(b)], c, f), (0, Some("fail")));
        // the limits: |baro| = BRGBAROFLAG is inconsistent, nis = BRGCHI2 is not; no barometer test: nis alone
        assert!(inconsistent(&Test { nis: 1.0, baro_sd: Some(5.0) }, c, f));
        assert!(!inconsistent(&Test { nis: 400.0, baro_sd: Some(4.99) }, c, f));
        assert!(!inconsistent(&Test { nis: 399.0, baro_sd: None }, c, f));
        // BRGCHI2=0: everything consistent, the base
        assert!(!inconsistent(&Test { nis: 5000.0, baro_sd: Some(-20.0) }, 0.0, f));
        assert_eq!(choose(&[t(5000.0, Some(-20.0)), t(1.0, None)], 0.0, f), (0, None));
        // BRGRETRY
        assert_eq!(parse_retry("3,6,9,12").unwrap(), vec![(3.0, 0.0), (6.0, 0.0), (9.0, 0.0), (12.0, 0.0)]);
        assert_eq!(parse_retry(" 3, 4.5:10 ,0:5").unwrap(), vec![(3.0, 0.0), (4.5, 10.0), (0.0, 5.0)]);
        assert!(parse_retry("none").unwrap().is_empty() && parse_retry(" ").unwrap().is_empty());
        assert_eq!(retry_str(&parse_retry("3,4.5:10").unwrap()), "3,4.5:10");
        assert_eq!(retry_str(&[]), "none");
        for bad in ["3,,6", "x", "3:", "-3", "0", "0:0", "3:4:5", "3;6", "nan", "3:-1"] {
            let e = parse_retry(bad).unwrap_err();
            assert!(e.starts_with("BRGRETRY=") && e.contains("`back` or `back:delay`"), "{}: {}", bad, e);
        }
    }

    /// The retries through `run`: two segments of noise-free samples, the first one's velocity 1 m/s wrong over its
    /// last 2 s (as a filter going wrong before its segment ends), the second in a world turned and moved. The base
    /// bridge (from the first segment's last pose) is inconsistent; the try 3 s back starts from a correct state and is
    /// used: t_b, replaced_b and the replaced lines (the bridge's velocity, the observation counts kept) are the try's.
    /// A first try that cannot be made (b before the segment's start) is skipped. BRGCHI2=0: the base as before; no
    /// tries: the base with the word fail.
    #[test]
    fn bridge_retry_run() {
        let n = 600;
        let (imu, stamp) = synth(n);
        let w = win(7.8e-4, 1.7e-4, false);
        let tr = truth(&w, &imu, n);
        let line = |k: usize, x: &Nav| {
            let mut l = Line { t: stamp[k], p: V3d::zeros(), q: [1.0, 0.0, 0.0, 0.0], v: V3d::zeros(), ba: V3d::zeros(), bg: V3d::zeros(), nobs: 5, npts: 6, ngate: 0, total: stamp[k], text: None };
            l.set(x, &V3d::zeros());
            l.fmt()
        };
        // segment 0: frames 0 ..= 250 (t 100 .. 125), wrong from frame 231 (t 123.1); segment 1: frames 300 ..= 600
        // (t 130 .. 160)
        let yw = Yaw::new(0.9, V3::new(20.0, -5.0, 1.0));
        let mut txt = String::new();
        for k in 0..=250 {
            let mut x = tr[k];
            if k > 230 {
                x.v += V3::new(1.0, 0.0, 0.0);
            }
            txt += &line(k, &x);
        }
        for k in 300..=n {
            txt += &line(k, &yw.apply(&tr[k]));
        }
        let dir = std::env::current_exe().unwrap().parent().unwrap().join(format!("srif_bridge_retry_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let tp = dir.join("traj.txt");
        std::fs::write(&tp, &txt).unwrap();
        std::fs::write(dir.join("traj.txt.seg"), "# seg ...\n0 0 100 250 125 0 0 0 0 - 251 0 0 lost 20 6 6 points\n1 300 130 600 160 1 0 0 0 0 301 0 0 end - - - -\n").unwrap();
        let out = dir.join("joined.txt");
        let mut mk = || -> Result<Setup, i32> {
            let mut e = crate::brk::Brk::new(&crate::points::Data::default(), Config::from_env(), w.g);
            e.w.sa = w.sa;
            e.w.sg = w.sg;
            Ok(Setup { e, imu: imu.clone(), stamp: stamp.clone() })
        };
        let o = |chi2max: f64, retry: Vec<(f64, f64)>| Opts { cdelay: 2.0, bback: 0.0, drop: "auto".into(), droplen: 120.0, droplead: 0.0, cal: CalMode::Off, caltab: None, smoothed: false, iter: 20, max_iter: 20, tol: crate::prec!(1e-4, 1e-3), seg: None, baro: None, baro_sd: 1.0, baro_win: 2.0, baro_use: true, baro_flag: 5.0, chi2max, retry };
        // the .brg's columns by name, and the joined trajectory's line at t
        let brg = || -> std::collections::HashMap<String, String> {
            let b = std::fs::read_to_string(dir.join("joined.txt.brg")).unwrap();
            let names: Vec<&str> = b.lines().rfind(|l| l.starts_with("# gap ")).unwrap()[2..].split_whitespace().collect();
            let rows: Vec<&str> = b.lines().filter(|l| !l.starts_with('#')).collect();
            assert_eq!(rows.len(), 1);
            let vals: Vec<&str> = rows[0].split_whitespace().collect();
            assert_eq!(names.len(), vals.len());
            names.iter().zip(&vals).map(|(a, b)| (a.to_string(), b.to_string())).collect()
        };
        let at = |t: f64| -> Line {
            let s = std::fs::read_to_string(&out).unwrap();
            s.lines().map(|l| Line::parse(l).unwrap()).find(|l| (l.t - t).abs() < 1e-6).unwrap()
        };
        let num = |m: &std::collections::HashMap<String, String>, k: &str| m[k].parse::<f64>().unwrap();
        let mut p = |o: &Opts| run_with("unused", tp.to_str().unwrap(), out.to_str().unwrap(), o, &mut mk).unwrap();
        // the default tries: the base inconsistent, the try 3 s back used
        p(&o(400.0, vec![(3.0, 0.0), (6.0, 0.0)]));
        let m = brg();
        eprintln!("retry: t_b {} replaced_b {} nis {} nis_base {} tries {} flag {}", m["t_b"], m["replaced_b"], m["nis"], m["nis_base"], m["tries"], m["flag"]);
        assert!(num(&m, "nis_base") > 400.0 && num(&m, "nis") < 1.0, "{:?}", m);
        assert!((num(&m, "t_b") - 122.0).abs() < 1e-6 && m["replaced_b"] == "30" && m["tries"] == "2", "{:?}", m);
        assert!(m["retry_back"] == "3" && m["retry_delay"] == "0" && m["baro_base"] == "-" && m["flag"] == "ok", "{:?}", m);
        // a replaced line: the bridge's velocity (the truth), the counts kept; b itself as it was
        let l = at(124.0);
        assert!((l.v - v3d(&tr[240].v)).norm() < crate::prec!(1e-6, 1e-3) && l.nobs == 5 && l.npts == 6, "{:?}", l);
        assert_eq!(at(122.0).fmt(), line(220, &tr[220]));
        let joined = std::fs::read_to_string(&out).unwrap();
        // a first try that cannot be made: skipped, not counted
        p(&o(400.0, vec![(30.0, 0.0), (3.0, 0.0)]));
        let m = brg();
        assert!(m["tries"] == "2" && m["retry_back"] == "3" && m["replaced_b"] == "30", "{:?}", m);
        assert_eq!(std::fs::read_to_string(&out).unwrap(), joined);
        // BRGCHI2=0: the base, no word
        p(&o(0.0, vec![(3.0, 0.0)]));
        let m = brg();
        assert!((num(&m, "t_b") - 125.0).abs() < 1e-6 && m["replaced_b"] == "0" && m["tries"] == "1" && m["flag"] == "check" && m["retry_back"] == "0", "{:?}", m);
        assert_eq!(m["nis"], m["nis_base"]);
        let base = std::fs::read_to_string(&out).unwrap();
        assert!((at(124.0).v - v3d(&tr[240].v)).norm() > 0.5);
        // no tries: the base, fail
        p(&o(400.0, vec![]));
        let m = brg();
        assert!((num(&m, "t_b") - 125.0).abs() < 1e-6 && m["tries"] == "1" && m["flag"] == "check,fail", "{:?}", m);
        assert_eq!(std::fs::read_to_string(&out).unwrap(), base);
        for f in ["traj.txt", "traj.txt.seg", "joined.txt", "joined.txt.brg"] {
            let _ = std::fs::remove_file(dir.join(f));
        }
        let _ = std::fs::remove_dir(&dir);
    }
}
