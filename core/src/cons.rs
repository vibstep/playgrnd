//! Consider states (`CONS`): calibration columns the filter uses with their uncertainty but does not update (the
//! Schmidt filter), or updates only by a share (`CONSBETA`: the partial update of Ramos and Brink).
//!
//! Design: experiments/msckf_curvature_cpp/causal/sliding_marg/real/report/consider_rts_design.md, section 2;
//! numerical reference of the rewrite: tools/schmidt_check.py there. Two rules:
//!   1. In a solve the considered columns are free, and afterwards their values are put back (`cons_save` at the top of
//!      `solve`, `cons_put_back` right after its iteration loop). The other variables then take the x part of the joint
//!      solution, which is the step of the Schmidt gain. The points keep the values they got.
//!   2. What the memory (rx, dx) learns about the considered columns in a slide is taken out again: the marginal
//!      (m-, P-) of the calibration columns (the first n_cal dense columns) is taken at the start of `slide`
//!      (`cons_snapshot`), (m+, P+) at its end, and the first n_cal rows of the block are rewritten (`cons_rewrite`) so
//!      that the marginal becomes P++ = P+ + G (P- - P+) G, m++ = m+ + G (m- - m+), G = diag(gamma), gamma = 1 -
//!      CONSBETA on the considered columns and 0 on every other one; the rest of the joint (the marginal of the other
//!      columns and the regression of the calibration columns on them) is unchanged. These are the partial-update
//!      equations (14, 15 of Ramos and Brink); for gamma = 1 the Schmidt filter. With CONSBETA > 0 the values of the
//!      considered columns then move by m++ - m- (a dense step that is zero elsewhere); with 0 they never move.
//!
//! Known approximations (design 2.3): the prior rows of live points keep what they hold on the considered columns
//! until the point is eliminated (then it enters rx and is taken out at that slide's rewrite); CONSBETA is one number
//! for the run (`cons_gamma` is where a rule would set the weights per frame); whole tokens only, no eigen-directions.
//! The safe start (CALHOLD, `cal_inflate`, the walk) acts outside the bracket and is kept.
//! CONSLOG=<n>: every n-th frame a line per considered column: sd before the slide, what the slide would have left,
//! what is kept, the value (the deviation its dense column stands for).
use crate::Real;
use crate::brk::Brk;
use crate::calx::{CalVals, CalX, DA_RC, NIC0};
use crate::config::{env, env_str};
use crate::fmt::g6;
use crate::mat::{M, M3, V, V3};
use crate::nav::exp_r;
use nalgebra::{DMatrix, DVector};

/// matrices and vectors in double, whatever `Real` is (the rewrite is done in double)
type D = DMatrix<f64>;
type DV = DVector<f64>;

/// The switch and what the bracket around a slide counts.
#[derive(Default)]
pub struct Cons {
    pub on: bool,
    /// the considered calibration columns (dense column indices, increasing; empty when off)
    pub cols: Vec<usize>,
    /// CONSBETA: the share of the update they receive (0: the Schmidt filter)
    pub beta: Real,
    /// CONSLOG: a log line every n-th frame (0: none)
    pub log_n: usize,
    /// whole blocks considered: the rotation / position of camera k, some column of calx.rs
    pub rot: [bool; crate::MAXCAM],
    pub pos: [bool; crate::MAXCAM],
    pub calx: bool,
    /// rewrites done; skipped (rank-deficient block); done after the block was triangularized again
    pub n_done: usize,
    pub n_skip: usize,
    pub n_retri: usize,
    /// rewrites done in which a weak column (an unconstrained direction outside the calibration) was left free, in
    /// the marginal before or after the slide; the largest |num| / sc of their coupling tests
    pub n_weak: usize,
    pub weak_worst: f64,
}

/// What the block says of the calibration columns: marginal mean and covariance (in the coordinates of
/// `Win::dense_delta`).
pub struct Marg {
    pub m: DV,
    pub p: D,
    /// None: no weak column; Some(x): weak columns were left free, x the largest |num| / sc of their coupling test
    pub weak: Option<f64>,
}

/// The result of a rewrite: the marginal the slide left (m+, P+), the mean that is kept (m++) and the variances that
/// are kept (the diagonal of P++).
pub struct Out {
    pub m_plus: DV,
    pub p_plus: D,
    pub m_new: DV,
    pub p_new_diag: Vec<f64>,
    /// as `Marg::weak`, for the marginal the slide left
    pub weak: Option<f64>,
}

/// (solve) the values of the calibration that are put back after the iteration loop
pub struct ConsVals {
    rc: [M3; crate::MAXCAM],
    tc: [V3; crate::MAXCAM],
    v: CalVals,
}

/// (slide) the marginal at the start of the slide, or why it could not be taken
pub struct ConsSnap {
    before: Result<Marg, &'static str>,
}

/// `pat` replaced by blanks wherever it occurs in `s` (with `no_digit_after`: only where no digit follows, the rule of
/// the token `ro` of `rig::cal_tok_readout`)
fn blank(s: &str, pat: &str, no_digit_after: bool) -> String {
    let (b, p) = (s.as_bytes(), pat.as_bytes());
    let mut out: Vec<u8> = b.to_vec();
    let mut i = 0;
    while !p.is_empty() && i + p.len() <= b.len() {
        let follows_digit = i + p.len() < b.len() && b[i + p.len()].is_ascii_digit();
        if &b[i..i + p.len()] == p && !(no_digit_after && follows_digit) {
            for x in &mut out[i..i + p.len()] {
                *x = b' ';
            }
            i += p.len();
        } else {
            i += 1;
        }
    }
    String::from_utf8(out).unwrap_or_default()
}

/// CONS, CONSBETA, CONSLOG (called at the end of `cal::setup`, and where it returns because CAL is not set). The tokens
/// of CONS are tokens of CAL, matched by the same rule (`r<k> t<k> i<k> gm am td ta`, `oc<k> ro<k>` / `tc ro`, `gs g2
/// ao gn an`); every column of a token's block is considered. Err(exit code): a token that is not a calibration state
/// of the run, CONSBETA outside [0, 1), lifted points, the GPU.
pub fn setup(e: &mut Brk) -> Result<(), i32> {
    let s = match env_str("CONS") {
        Some(s) if !s.trim().is_empty() => s,
        _ => return Ok(()),
    };
    let cal = env_str("CAL").unwrap_or_default();
    if e.w.n_cal == 0 {
        eprintln!("CONS={}: needs calibration states (CAL={}): the tokens of CONS are a subset of those of CAL", s, cal);
        return Err(1);
    }
    if e.w.cfg.lift {
        eprintln!("CONS: the consider states are not supported with lifted points (LIFT)");
        return Err(1);
    }
    #[cfg(feature = "cuda")]
    if crate::gpu::on() {
        eprintln!("CONS is not supported on the GPU paths");
        return Err(1);
    }
    let beta = env("CONSBETA", 0.0);
    if !(beta >= 0.0 && beta < 1.0) {
        eprintln!("CONSBETA={}: the share of the update the considered states receive, in [0, 1)", g6(beta));
        return Err(1);
    }
    // the blocks of calibration columns of this run, each with whether CONS names it (the rule of CAL) and the
    // spellings that name it (to find what is left over)
    struct Tok {
        name: String,
        alias: Vec<(String, bool)>,
        col: usize,
        n: usize,
        /// 0: rotation of camera `cam`, 1: its position, 2: a block of calx.rs
        kind: u8,
        cam: usize,
        hit: bool,
    }
    let mut toks: Vec<Tok> = Vec::new();
    for c in 0..crate::MAXCAM {
        if e.w.cal_col[c] >= 0 {
            let nm = format!("r{}", c);
            let hit = s.contains(nm.as_str());
            toks.push(Tok { name: nm.clone(), alias: vec![(nm, false)], col: e.w.cal_col[c] as usize, n: 3, kind: 0, cam: c, hit });
        }
        if e.w.cal_t[c] >= 0 {
            let nm = format!("t{}", c);
            let hit = s.contains(nm.as_str());
            toks.push(Tok { name: nm.clone(), alias: vec![(nm, false)], col: e.w.cal_t[c] as usize, n: 3, kind: 1, cam: c, hit });
        }
    }
    for (name, col, n) in e.w.x.blocks() {
        // (timing.rs) a time offset or readout of a camera: the rule of `rig::cal_tok_offset` / `cal_tok_readout`
        let mut tm: Option<(usize, usize)> = None;
        for c in 0..crate::MAXCAM {
            for j in 0..2 {
                if e.w.x.cal_rs[c][j] == col as i32 {
                    tm = Some((c, j));
                }
            }
        }
        let (hit, alias) = match tm {
            Some((c, 0)) => {
                let mut a = vec![(format!("oc{}", c), false)];
                if c == 2 {
                    a.push(("tc".to_string(), false));
                }
                (crate::rig::cal_tok_offset(&s, c), a)
            }
            Some((c, _)) => {
                let mut a = vec![(format!("ro{}", c), false)];
                if c == 2 {
                    a.push(("ro".to_string(), true));
                }
                (crate::rig::cal_tok_readout(&s, c), a)
            }
            None => (s.contains(name.as_str()), vec![(name.clone(), false)]),
        };
        toks.push(Tok { name, alias, col, n, kind: 2, cam: 0, hit });
    }
    // what CONS holds beyond the tokens it matched is an error (a typo, or a state that CAL does not open)
    let mut al: Vec<(String, bool)> = toks.iter().filter(|t| t.hit).flat_map(|t| t.alias.iter().cloned()).collect();
    al.sort_by(|a, b| b.0.len().cmp(&a.0.len()));
    let mut rest = s.clone();
    for (p, nd) in &al {
        rest = blank(&rest, p, *nd);
    }
    let bad: Vec<&str> = rest.split(|c: char| c.is_whitespace() || c == ',' || c == '+' || c == ';').filter(|t| !t.is_empty()).collect();
    if !bad.is_empty() {
        eprintln!("CONS={}: {} not among the calibration states of this run (CAL={}): the tokens of CONS are a subset of those of CAL", s, bad.join(" "), cal);
        return Err(1);
    }
    if !toks.iter().any(|t| t.hit) {
        eprintln!("CONS={}: no token", s);
        return Err(1);
    }
    let mut cons = Cons { on: true, beta, log_n: env("CONSLOG", 0.0).max(0.0) as usize, ..Default::default() };
    let mut names: Vec<String> = Vec::new();
    for t in toks.iter().filter(|t| t.hit) {
        for a in t.col..t.col + t.n {
            cons.cols.push(a);
        }
        match t.kind {
            0 => cons.rot[t.cam] = true,
            1 => cons.pos[t.cam] = true,
            _ => cons.calx = true,
        }
        names.push(t.name.clone());
    }
    cons.cols.sort();
    cons.cols.dedup();
    let cn: Vec<&str> = cons.cols.iter().map(|&a| e.w.x.names[a].as_str()).collect();
    eprintln!(
        "CONS: considered states {} ({} columns: {}), CONSBETA {}: {}",
        names.join(" "),
        cons.cols.len(),
        cn.join(" "),
        g6(beta),
        if beta > 0.0 { "partial update, they receive that share of what the slides teach" } else { "the Schmidt filter, used with their uncertainty and never updated" }
    );
    e.cons = cons;
    Ok(())
}

/// entry j of [Dg (9) | Da (6) | td | ta | further fields] set (the counterpart of `CalVals::imu`)
fn imu_set(v: &mut CalVals, j: usize, x: Real) {
    match j {
        0..=8 => v.dg[(j / 3, j % 3)] = x,
        9..=14 => v.da[DA_RC[j - 9]] = x,
        15 => v.td = x,
        16 => v.ta = x,
        _ => v.ext[j - NIC0] = x,
    }
}

/// the value of calibration column `a` copied from `from` to `to` (a column of calx.rs; false: an extrinsics column,
/// nothing done). The same search as `CalX::value_of`.
fn copy_col(x: &CalX, from: &CalVals, to: &mut CalVals, a: usize) -> bool {
    for c in 0..crate::MAXCAM {
        if x.cal_k[c] >= 0 && a >= x.cal_k[c] as usize && a < x.cal_k[c] as usize + x.nk {
            let q = x.kidx[a - x.cal_k[c] as usize];
            to.kd[c][q] = from.kd[c][q];
            return true;
        }
    }
    for c in 0..crate::MAXCAM {
        for j in 0..2 {
            if x.cal_rs[c][j] >= 0 && a == x.cal_rs[c][j] as usize {
                to.rs[c][j] = from.rs[c][j];
                return true;
            }
        }
    }
    if let Some(&(_, j)) = x.icols.iter().find(|y| y.0 == a) {
        imu_set(to, j, from.imu(j));
        return true;
    }
    false
}

// ---- the rewrite of the first rows (design 2.2), in double

/// the rank threshold: a diagonal element of the block is "safely non-zero" when it is above this share of the norm
/// of its column (the threshold of `partial_qr` in `cal_walk`).
/// (CONS, open) the design says "not safely non-zero" without a number; this one is a guess to be checked with the
/// skip counts of CONSLOG on a recording.
fn tol64() -> f64 {
    if crate::SINGLE {
        1e-5
    } else {
        1e-11
    }
}

/// the coupling test of a weak column (`marginal`): its direction is taken not to reach calibration row a when the
/// numerator of y[a, j] is at most this share of the sum of the magnitudes of its terms. In single precision the rows
/// carry relative errors of about 6e-8 each and the numerator is a sum with cancellation over up to a few hundred
/// terms: 1e-4 (about 1000 units of rounding of f32), against 1e-8 in double.
fn ctol() -> f64 {
    if crate::SINGLE {
        1e-4
    } else {
        1e-8
    }
}
/// the absolute floor of the coupling test (a numerator and scale of exactly zero pass)
const CFLOOR: f64 = 1e-300;

/// Householder triangularization in place of the first min(m, n) columns (all columns transformed). A column with
/// nothing below its diagonal is left as it is; a reflection only spans the rows down to the last non-zero entry of
/// its column (a nearly triangular matrix costs little).
fn house_upper(a: &mut D) {
    let (m, n) = a.shape();
    let mut v = vec![0.0f64; m];
    for j in 0..m.min(n) {
        let mut last = j;
        for i in (j + 1..m).rev() {
            if a[(i, j)] != 0.0 {
                last = i;
                break;
            }
        }
        if last == j {
            continue;
        }
        let len = last - j + 1;
        let mut nrm2 = 0.0;
        for i in 0..len {
            v[i] = a[(j + i, j)];
            nrm2 += v[i] * v[i];
        }
        let nrm = nrm2.sqrt();
        let alpha = if v[0] > 0.0 { -nrm } else { nrm };
        v[0] -= alpha;
        let mut vn2 = 0.0;
        for i in 0..len {
            vn2 += v[i] * v[i];
        }
        if vn2 > 0.0 {
            for c in j + 1..n {
                let mut s = 0.0;
                for i in 0..len {
                    s += v[i] * a[(j + i, c)];
                }
                let w = 2.0 * s / vn2;
                if w != 0.0 {
                    for i in 0..len {
                        let t = w * v[i];
                        a[(j + i, c)] -= t;
                    }
                }
            }
        }
        a[(j, j)] = alpha;
        for i in j + 1..=last {
            a[(i, j)] = 0.0;
        }
    }
}

/// lower Cholesky factor (None: not positive definite)
fn chol_lower(a: &D) -> Option<D> {
    let n = a.nrows();
    let mut l = D::zeros(n, n);
    for j in 0..n {
        let mut s = a[(j, j)];
        for q in 0..j {
            s -= l[(j, q)] * l[(j, q)];
        }
        if !(s > 0.0) || !s.is_finite() {
            return None;
        }
        let d = s.sqrt();
        l[(j, j)] = d;
        for i in j + 1..n {
            let mut t = a[(i, j)];
            for q in 0..j {
                t -= l[(i, q)] * l[(j, q)];
            }
            l[(i, j)] = t / d;
        }
    }
    Some(l)
}

/// L^-1 of a lower triangular L
fn lower_inv(l: &D) -> D {
    let n = l.nrows();
    let mut x = D::zeros(n, n);
    for c in 0..n {
        for i in c..n {
            let mut s = if i == c { 1.0 } else { 0.0 };
            for j in c..i {
                s -= l[(i, j)] * x[(j, c)];
            }
            x[(i, c)] = s / l[(i, i)];
        }
    }
    x
}

/// The block [R | d] in double (k x (k + 1)), upper triangular, with the columns no row involves marked (`zero`):
/// variables the block says nothing about (a frame's velocity and biases while its inertial factors are raw), which
/// take no part. `retri`: it had to be triangularized again (then every row differs from rx).
struct Tri {
    r: D,
    zero: Vec<bool>,
    /// columns of the other variables (j >= nc) that rows involve but whose diagonal is not safely non-zero: an
    /// unconstrained direction of the block; `marginal` leaves it free when it does not reach the calibration
    weak: Vec<bool>,
    retri: bool,
}

/// [rx | dx] made a `Tri`. Err: a calibration column without a row, or a calibration column without a safely non-zero
/// diagonal (the marginal of the calibration columns is not defined and cannot be fixed up). Such a column of the
/// other variables is marked weak (see `marginal`).
fn prepare(rx: &M, dx: &V, nc: usize) -> Result<Tri, &'static str> {
    let k = rx.nrows();
    if rx.ncols() != k || dx.len() != k || nc == 0 || nc > k {
        return Err("the block does not have the shape of the calibration");
    }
    let mut r = D::zeros(k, k + 1);
    for j in 0..k {
        for i in 0..k {
            r[(i, j)] = rx[(i, j)] as f64;
        }
    }
    for i in 0..k {
        r[(i, k)] = dx[i] as f64;
    }
    if !r.iter().all(|x| x.is_finite()) {
        return Err("the block is not finite");
    }
    // (CONS, open) the design skips every block with a zero diagonal element. A column that no row involves at all is
    // not a defect, and it is common: a block frame's velocity and biases while its inertial factors are still raw
    // (`elim_frame` tests exactly this, `amax(cols(rx, col + 6, 9)) == 0.0`). Such a variable is independent of all
    // the others and unconstrained, so the marginal of the calibration and the regression on it (zero) are defined;
    // it is left out instead of skipping the rewrite at almost every slide. Any other zero diagonal is still skipped.
    let zero: Vec<bool> = (0..k).map(|j| (0..k).all(|i| r[(i, j)] == 0.0)).collect();
    if zero[..nc].iter().any(|&z| z) {
        return Err("a calibration column has no row");
    }
    // triangular, and the rows of the empty columns empty (as `add_cols` and the reflections of `ingest_rows` leave
    // them): then the rows are used as they are
    let mut clean = true;
    'c: for j in 0..k {
        for i in j + 1..k {
            if r[(i, j)] != 0.0 {
                clean = false;
                break 'c;
            }
        }
    }
    if clean {
        for j in 0..k {
            if zero[j] && (0..k).any(|c| r[(j, c)] != 0.0) {
                clean = false;
                break;
            }
        }
    }
    let mut retri = false;
    // (CONS, open) design step 1 triangularizes when rx is not upper triangular; here also when an empty column has a
    // non-empty row (rows that `tri_qr` of a stack can leave). Then every row of the block is written back (an
    // orthogonally equivalent factor: same information, the constant of the cost dropped), not only the first n_cal.
    if !clean {
        // the involved columns and the right-hand side triangularized; row i of the triangle (pivot on the involved
        // column jc[i]) is put in row jc[i], so that the block is upper triangular in its own column order with empty
        // rows for the empty columns (what is left below the triangle is a constant of the cost: dropped)
        let jc: Vec<usize> = (0..k).filter(|&j| !zero[j]).collect();
        let nj = jc.len();
        let mut s = D::zeros(k, nj + 1);
        for (t, &j) in jc.iter().enumerate() {
            for i in 0..k {
                s[(i, t)] = r[(i, j)];
            }
        }
        for i in 0..k {
            s[(i, nj)] = r[(i, k)];
        }
        house_upper(&mut s);
        r = D::zeros(k, k + 1);
        for i in 0..nj {
            let row = jc[i];
            for (t, &j) in jc.iter().enumerate() {
                if t >= i {
                    r[(row, j)] = s[(i, t)];
                }
            }
            r[(row, k)] = s[(i, nj)];
        }
        retri = true;
    }
    let tol = tol64();
    let mut weak = vec![false; k];
    for j in 0..k {
        if zero[j] {
            continue;
        }
        let mut cn = 0.0;
        for i in 0..=j {
            cn += r[(i, j)] * r[(i, j)];
        }
        if !(r[(j, j)].abs() > tol * cn.sqrt()) {
            // (a calibration column has prior rows of its own: a defect there cannot be fixed up; a column of the
            // other variables is weak, and `marginal` decides whether its direction reaches the calibration)
            if j < nc {
                return Err("a diagonal element of the calibration is not safely non-zero (rank-deficient)");
            }
            weak[j] = true;
        }
    }
    Ok(Tri { r, zero, weak, retri })
}

/// Y, the first nc rows of R^-1 (zero on the empty columns: Y R = [I 0] solved column by column); m = Y d (the
/// marginal mean of the calibration columns), P = Y Y' (their marginal covariance); and None, or Some(largest |num| /
/// sc) when weak columns were left free.
/// A weak column j (>= nc, diagonal not safely non-zero): its numerator num[a] = -(sum over i<j of y[a,i] r[i,j]) is
/// the calibration part of the null vector [-R00^-1 r(0..j, j); 1; 0] of the block. Every calibration column has prior
/// rows of its own, so when num is zero (|num[a]| <= ctol sc[a] + CFLOOR, sc[a] = sum of |y[a,i] r[i,j]|) the
/// unconstrained direction does not reach the calibration, and y[., j] = 0 is the limit of leaving it free once row j
/// holds nothing else: what row j holds right of its diagonal (information on the later columns, which in the limit of
/// a weak prior on the direction moves to the rows below) is first rotated into the rows below (`push_down`, on a
/// working copy; the calibration rows, the only ones the rewrite writes back, are above and never change). The later
/// columns are then tested again on the changed rows. Err when the direction does reach the calibration (the marginal
/// is then not defined).
fn marginal(t: &Tri, nc: usize) -> Result<(D, DV, D, Option<f64>), &'static str> {
    let k = t.zero.len();
    let mut r: std::borrow::Cow<D> = std::borrow::Cow::Borrowed(&t.r);
    let mut pushed = false;
    let tol = tol64();
    let mut y = D::zeros(nc, k);
    let mut weak: Option<f64> = None;
    let mut sc = vec![0.0f64; nc];
    for j in 0..k {
        if t.zero[j] {
            continue;
        }
        if j < nc {
            y[(j, j)] = 1.0;
        }
        // (after a push-down the rows below it changed: the test of `prepare` on the rows as they are now)
        let wk = if pushed && j >= nc {
            let cn: f64 = (0..=j).map(|i| r[(i, j)] * r[(i, j)]).sum();
            !(r[(j, j)].abs() > tol * cn.sqrt())
        } else {
            t.weak[j]
        };
        if wk {
            sc.iter_mut().for_each(|s| *s = 0.0);
        }
        for i in 0..j {
            let rij = r[(i, j)];
            if rij == 0.0 || t.zero[i] {
                continue;
            }
            for a in 0..nc {
                let v = y[(a, i)] * rij;
                y[(a, j)] -= v;
                if wk {
                    sc[a] += v.abs();
                }
            }
        }
        if wk {
            let mut worst = weak.unwrap_or(0.0);
            for a in 0..nc {
                let num = y[(a, j)];
                if !(num.abs() <= ctol() * sc[a] + CFLOOR) {
                    eprintln!(
                        "CONS: the unconstrained direction of column {} (of {}) reaches calibration column {}: |num| {:e}, sc {:e}, ratio {:e} (tolerance {:e})",
                        j,
                        k,
                        a,
                        num.abs(),
                        sc[a],
                        num.abs() / sc[a].max(CFLOOR),
                        ctol()
                    );
                    return Err("an unconstrained direction reaches the calibration");
                }
                if sc[a] > 0.0 {
                    worst = worst.max(num.abs() / sc[a]);
                }
                y[(a, j)] = 0.0;
            }
            weak = Some(worst);
            push_down(r.to_mut(), j);
            pushed = true;
            continue;
        }
        let d = r[(j, j)];
        for a in 0..nc {
            let v = y[(a, j)] / d;
            y[(a, j)] = v;
        }
    }
    let mut m = DV::zeros(nc);
    for j in 0..k {
        let dj = r[(j, k)];
        if t.zero[j] || dj == 0.0 {
            continue;
        }
        for a in 0..nc {
            m[a] += y[(a, j)] * dj;
        }
    }
    let p = &y * y.transpose();
    Ok((y, m, p, weak))
}

/// Row j of the triangle [R | d] (k x (k + 1)) emptied: its entries right of the diagonal are rotated into the rows
/// below (a Givens rotation with row c for each later column c, from left to right, so that the triangle stays a
/// triangle), what is left (its diagonal, not safely non-zero, and a constant of the cost) is dropped. Same information
/// on the columns after j; column j keeps only its entries above the diagonal.
fn push_down(r: &mut D, j: usize) {
    let k = r.nrows();
    for c in j + 1..k {
        let b = r[(j, c)];
        if b == 0.0 {
            continue;
        }
        let a = r[(c, c)];
        let h = a.hypot(b);
        let (cs, sn) = (a / h, b / h);
        for q in c..=k {
            let (x, z) = (r[(c, q)], r[(j, q)]);
            r[(c, q)] = cs * x + sn * z;
            r[(j, q)] = cs * z - sn * x;
        }
    }
    for q in j..=k {
        r[(j, q)] = 0.0;
    }
}

/// Design 2.2, steps 2 to 5, on a prepared block: partition R = [Rcc Rcx; 0 Rxx], d = [dc; dxr]; A = -Rcc^-1 Rcx
/// (kept); Delta = G (P- - P+) G symmetrized, its negative eigenvalues set to 0 (a direction in which the memory
/// became wider inside the bracket is kept wider: nothing is taken away); Dcond = Rcc^-1 Rcc^-T + Delta; Rcc_new
/// upper triangular with Rcc_new' Rcc_new = Dcond^-1, Rcx_new = -Rcc_new A, dc_new = Rcc_new mc_new + Rcx_new mx with
/// mc_new = m+ + G (m- - m+). Written as T = Rcc_new Rcc^-1: [Rcc_new Rcx_new] = T [Rcc Rcx] and dc_new = T dc +
/// Rcc_new G (m- - m+) (the same, since Rcx mx = dc - Rcc m+), which needs no mean of the other columns. The first nc
/// rows of `t` are replaced only when everything is finite.
fn rewrite(t: &mut Tri, nc: usize, gamma: &[f64], before: &Marg) -> Result<Out, &'static str> {
    let k = t.zero.len();
    if gamma.len() != nc || before.m.len() != nc || before.p.nrows() != nc || before.p.ncols() != nc {
        return Err("the snapshot does not have the size of the calibration");
    }
    let (y, mp, pp, weak) = marginal(t, nc)?;
    // Rcc^-1: the first nc columns of Y
    let ci = D::from_fn(nc, nc, |i, j| y[(i, j)]);
    let mut dl = D::zeros(nc, nc);
    for a in 0..nc {
        for b in 0..nc {
            let v = 0.5 * ((before.p[(a, b)] - pp[(a, b)]) + (before.p[(b, a)] - pp[(b, a)]));
            dl[(a, b)] = gamma[a] * gamma[b] * v;
        }
    }
    let idx: Vec<usize> = (0..nc).filter(|&a| gamma[a] > 0.0).collect();
    if !idx.is_empty() {
        let ni = idx.len();
        let sub = D::from_fn(ni, ni, |i, j| dl[(idx[i], idx[j])]);
        let es = nalgebra::SymmetricEigen::new(sub);
        let mut cl = D::zeros(ni, ni);
        for q in 0..ni {
            let lam = es.eigenvalues[q];
            if !(lam > 0.0) {
                continue;
            }
            for i in 0..ni {
                for j in 0..ni {
                    let v = lam * es.eigenvectors[(i, q)] * es.eigenvectors[(j, q)];
                    cl[(i, j)] += v;
                }
            }
        }
        for i in 0..ni {
            for j in 0..ni {
                dl[(idx[i], idx[j])] = cl[(i, j)];
            }
        }
    }
    let dcond = &ci * ci.transpose() + &dl;
    let l = chol_lower(&dcond).ok_or("the widened conditional covariance is not positive definite")?;
    // U = the triangle of L^-1: U' U = L^-T L^-1 = Dcond^-1
    let mut u = lower_inv(&l);
    house_upper(&mut u);
    let tm = &u * &ci;
    let mut shift = DV::zeros(nc);
    let mut m_new = mp.clone();
    for a in 0..nc {
        shift[a] = gamma[a] * (before.m[a] - mp[a]);
        m_new[a] += shift[a];
    }
    let dc = DV::from_fn(nc, |a, _| t.r[(a, k)]);
    let dnew = &tm * &dc + &u * &shift;
    let mut rows = D::zeros(nc, k);
    for j in nc..k {
        if t.zero[j] {
            continue;
        }
        for a in 0..nc {
            let mut s = 0.0;
            for b in 0..nc {
                s += tm[(a, b)] * t.r[(b, j)];
            }
            rows[(a, j)] = s;
        }
    }
    if !(u.iter().all(|x| x.is_finite()) && rows.iter().all(|x| x.is_finite()) && dnew.iter().all(|x| x.is_finite())) {
        return Err("the new rows are not finite");
    }
    for a in 0..nc {
        for b in 0..nc {
            t.r[(a, b)] = if b >= a { u[(a, b)] } else { 0.0 };
        }
        for j in nc..k {
            t.r[(a, j)] = rows[(a, j)];
        }
        t.r[(a, k)] = dnew[a];
    }
    let p_new_diag: Vec<f64> = (0..nc).map(|a| pp[(a, a)] + dl[(a, a)]).collect();
    Ok(Out { m_plus: mp, p_plus: pp, m_new, p_new_diag, weak })
}

impl Cons {
    /// the marginal of the first nc columns of the block (rx, dx); Err: rank-deficient
    pub fn snapshot_of(rx: &M, dx: &V, nc: usize) -> Result<Marg, &'static str> {
        let t = prepare(rx, dx, nc)?;
        let (_, m, p, weak) = marginal(&t, nc)?;
        Ok(Marg { m, p, weak })
    }
    /// The rewrite of the first nc rows of (rx, dx) (all rows when the block had to be triangularized again), given the
    /// marginal `before` taken at the start of the bracket and the weights `gamma` (per calibration column). None:
    /// skipped and counted, (rx, dx) unchanged.
    pub fn rewrite_block(&mut self, rx: &mut M, dx: &mut V, nc: usize, gamma: &[f64], before: &Marg) -> Option<Out> {
        let mut t = match prepare(rx, dx, nc) {
            Ok(t) => t,
            Err(why) => {
                self.skip(why);
                return None;
            }
        };
        let o = match rewrite(&mut t, nc, gamma, before) {
            Ok(o) => o,
            Err(why) => {
                self.skip(why);
                return None;
            }
        };
        let k = t.zero.len();
        let nrow = if t.retri { k } else { nc };
        for j in 0..k {
            for i in 0..nrow {
                rx[(i, j)] = t.r[(i, j)] as Real;
            }
        }
        for i in 0..nrow {
            dx[i] = t.r[(i, k)] as Real;
        }
        self.n_done += 1;
        if t.retri {
            self.n_retri += 1;
        }
        // (a weak column left free in the marginal before or after the slide)
        if before.weak.is_some() || o.weak.is_some() {
            self.n_weak += 1;
            self.weak_worst = self.weak_worst.max(before.weak.unwrap_or(0.0)).max(o.weak.unwrap_or(0.0));
        }
        Some(o)
    }
    fn skip(&mut self, why: &str) {
        self.n_skip += 1;
        if self.n_skip == 1 {
            eprintln!("CONS: a rewrite of the block was skipped: {} (the considered columns keep what that slide taught them; further ones are counted in the CONSLOG lines)", why);
        }
    }
}

impl Brk {
    /// the considered calibration columns (dense column indices; empty when CONS is off)
    pub fn cons_cols(&self) -> &[usize] {
        &self.cons.cols
    }
    /// per calibration column the share of what a slide teaches that is taken out again: 1 - CONSBETA on the
    /// considered columns, 0 on the others (the one place where a rule could set the weights per frame)
    pub fn cons_gamma(&self) -> Vec<Real> {
        let mut g = vec![0.0 as Real; self.w.n_cal];
        if self.cons.on {
            for &a in &self.cons.cols {
                g[a] = 1.0 - self.cons.beta;
            }
        }
        g
    }
    /// (top of `solve`) the values of the calibration (None when CONS is off)
    pub fn cons_save(&self) -> Option<ConsVals> {
        if !self.cons.on {
            return None;
        }
        Some(ConsVals { rc: self.w.rc, tc: self.w.tc, v: self.w.x.v })
    }
    /// (right after the iteration loop of `solve`) the considered columns get back the values they had before the
    /// solve; every other variable keeps what the solve gave it
    pub fn cons_put_back(&mut self, s: Option<ConsVals>) {
        let s = match s {
            Some(s) => s,
            None => return,
        };
        for c in 0..crate::MAXCAM {
            if self.cons.rot[c] {
                self.w.rc[c] = s.rc[c];
            }
            if self.cons.pos[c] {
                self.w.tc[c] = s.tc[c];
            }
        }
        if self.cons.calx {
            let mut v = self.w.x.v;
            for &a in &self.cons.cols {
                copy_col(&self.w.x, &s.v, &mut v, a);
            }
            // (the observations shifted to the intrinsics and the segments cut at the offsets they now have)
            self.w.calx_set(&v);
        }
    }
    /// (start of `slide`) the marginal of the calibration columns before anything is ingested (None when off)
    pub fn cons_snapshot(&self) -> Option<ConsSnap> {
        if !self.cons.on {
            return None;
        }
        Some(ConsSnap { before: Cons::snapshot_of(&self.rx, &self.dx, self.w.n_cal) })
    }
    /// (every exit of `slide`) what the slide taught the memory about the considered columns is taken out again;
    /// with CONSBETA > 0 their values move by m++ - m-
    pub fn cons_rewrite(&mut self, s: Option<ConsSnap>) {
        let s = match s {
            Some(s) => s,
            None => return,
        };
        let nc = self.w.n_cal;
        let before = match s.before {
            Ok(b) => b,
            Err(why) => {
                self.cons.skip(why);
                self.cons_log(None, None);
                return;
            }
        };
        let gamma: Vec<f64> = self.cons_gamma().iter().map(|&g| g as f64).collect();
        let out = self.cons.rewrite_block(&mut self.rx, &mut self.dx, nc, &gamma, &before);
        if let Some(o) = out.as_ref() {
            if self.cons.beta > 0.0 {
                let mut ds = vec![0.0 as Real; nc];
                for &a in &self.cons.cols {
                    ds[a] = (o.m_new[a] - before.m[a]) as Real;
                }
                self.cons_value_step(&ds);
            }
        }
        self.cons_log(Some(&before), out.as_ref());
    }
    /// a step of the calibration columns (zero but on the considered ones), applied as `solve` applies a step
    fn cons_value_step(&mut self, ds: &[Real]) {
        for c in 0..crate::MAXCAM {
            if self.cons.rot[c] && self.w.cal_col[c] >= 0 {
                let a = self.w.cal_col[c] as usize;
                self.w.rc[c] *= exp_r(&V3::new(ds[a], ds[a + 1], ds[a + 2]));
            }
            if self.cons.pos[c] && self.w.cal_t[c] >= 0 {
                let a = self.w.cal_t[c] as usize;
                self.w.tc[c] += V3::new(ds[a], ds[a + 1], ds[a + 2]);
            }
        }
        if self.cons.calx {
            self.w.calx_step(ds);
        }
    }
    /// CONSLOG: one line every n-th frame
    fn cons_log(&self, before: Option<&Marg>, out: Option<&Out>) {
        let n = self.cons.log_n;
        if n == 0 {
            return;
        }
        let id = self.w.fr.back().map(|f| f.id).unwrap_or(-1);
        if id < 0 || (id as usize) % n != 0 {
            return;
        }
        let dl = self.w.dense_delta();
        let sd = |x: f64| g6(x.max(0.0).sqrt());
        let mut s = format!(
            "CONS frame {} (rewrites {}, skipped {}, triangularized again {}, with a weak column {} (largest coupling ratio {})):",
            id,
            self.cons.n_done,
            self.cons.n_skip,
            self.cons.n_retri,
            self.cons.n_weak,
            g6(self.cons.weak_worst)
        );
        for &a in &self.cons.cols {
            let (p0, p1, p2) = match (before, out) {
                (Some(b), Some(o)) => (sd(b.p[(a, a)]), sd(o.p_plus[(a, a)]), sd(o.p_new_diag[a])),
                (Some(b), None) => (sd(b.p[(a, a)]), "-".to_string(), "-".to_string()),
                _ => ("-".to_string(), "-".to_string(), "-".to_string()),
            };
            s.push_str(&format!(" | {} sd {} -> {} kept {} value {}", self.w.x.names[a], p0, p1, p2, g6(dl[a])));
        }
        eprintln!("{}", s);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mat::{blk, set_blk};

    /// uniform numbers in [-0.5, 0.5) (the generator of the tests of qr.rs)
    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> f64 {
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((self.0 >> 11) as f64) / ((1u64 << 53) as f64) - 0.5
        }
        fn mat(&mut self, m: usize, n: usize) -> D {
            D::from_fn(m, n, |_, _| self.next())
        }
        fn vec(&mut self, n: usize) -> DV {
            DV::from_fn(n, |_, _| self.next())
        }
    }
    fn to_m(a: &D) -> M {
        M::from_fn(a.nrows(), a.ncols(), |i, j| a[(i, j)] as Real)
    }
    fn to_d(a: &M) -> D {
        D::from_fn(a.nrows(), a.ncols(), |i, j| a[(i, j)] as f64)
    }
    fn to_v(a: &DV) -> V {
        V::from_fn(a.len(), |i, _| a[i] as Real)
    }
    fn to_dv(a: &V) -> DV {
        DV::from_fn(a.len(), |i, _| a[i] as f64)
    }
    fn maxabs(s: &[f64]) -> f64 {
        s.iter().fold(0.0f64, |x, y| x.max(y.abs()))
    }
    fn tol() -> f64 {
        crate::tol(1e-9) as f64
    }
    /// a random upper triangular prior factor of n columns (as tools/schmidt_check.py: the triangle of a random
    /// (n + 3) x n matrix)
    fn prior(g: &mut Lcg, n: usize) -> M {
        let s = to_m(&g.mat(n + 3, n));
        blk(&crate::qr::tri_qr(&s), 0, 0, n, n)
    }
    /// joint covariance and mean of a block of full rank
    fn joint(rx: &M, dx: &V) -> (D, DV) {
        let ri = to_d(rx).try_inverse().expect("an invertible block");
        let p = &ri * ri.transpose();
        let m = &ri * to_dv(dx);
        (p, m)
    }
    /// the plain update: the measurement rows [h | y] (unit noise) stacked under the block, triangularized
    fn update(rx: &M, dx: &V, h: &D, y: &DV) -> (M, V) {
        let (n, m) = (rx.nrows(), h.nrows());
        let mut s = M::zeros(n + m, n + 1);
        set_blk(&mut s, 0, 0, rx);
        for i in 0..n {
            s[(i, n)] = dx[i];
        }
        for i in 0..m {
            for j in 0..n {
                s[(n + i, j)] = h[(i, j)] as Real;
            }
            s[(n + i, n)] = y[i] as Real;
        }
        let r = crate::qr::tri_qr(&s);
        (blk(&r, 0, 0, n, n), V::from_fn(n, |i, _| r[(i, n)]))
    }
    /// one batch in covariance form with the gain's row of calibration column a scaled by 1 - gamma[a] (gamma 1: the
    /// Schmidt filter, that row zero), Joseph form (valid for any gain), unit measurement noise
    fn cov_step(p: &mut D, x: &mut DV, h: &D, y: &DV, gamma: &[f64]) {
        let (n, m) = (p.nrows(), h.nrows());
        let s = h * &*p * h.transpose() + D::identity(m, m);
        let mut k = &*p * h.transpose() * s.try_inverse().expect("an invertible innovation covariance");
        for i in 0..gamma.len() {
            for j in 0..m {
                k[(i, j)] *= 1.0 - gamma[i];
            }
        }
        let innov = y - h * &*x;
        *x += &k * innov;
        let a = D::identity(n, n) - &k * h;
        *p = &a * &*p * a.transpose() + &k * k.transpose();
    }

    /// Several sequential batches through the rewrite against the covariance-form filter with the same gain rows, and
    /// each rewrite against the partial-update equations on the joint distribution: P++ = P+ + G (P- - P+) G, m++ =
    /// m+ + G (m- - m+) with G zero on every column that is not considered. Calibration columns 1 and 3 of 0..5 are
    /// considered, 0 2 4 not (interleaved), behind them 6 other columns.
    fn against_covariance_form(gamma_c: f64, seed: u64) {
        let (nc, nx, m, steps) = (5, 6, 4, 5);
        let n = nc + nx;
        let mut gamma = vec![0.0; nc];
        gamma[1] = gamma_c;
        gamma[3] = gamma_c;
        let mut g = Lcg(seed);
        let mut rx = prior(&mut g, n);
        let mut dx = to_v(&(g.vec(n) * 0.3));
        let (mut p, mut x) = joint(&rx, &dx);
        let x0 = x.clone();
        let mut gf = D::zeros(n, n);
        for a in 0..nc {
            gf[(a, a)] = gamma[a];
        }
        let mut cons = Cons::default();
        let (mut worst_cov, mut worst_eq) = (0.0f64, 0.0f64);
        for _ in 0..steps {
            let h = g.mat(m, n);
            let y = g.vec(m);
            cov_step(&mut p, &mut x, &h, &y, &gamma);
            let (pm, mm) = joint(&rx, &dx);
            let before = Cons::snapshot_of(&rx, &dx, nc).expect("a block of full rank");
            // the snapshot is the calibration part of the joint
            for a in 0..nc {
                worst_eq = worst_eq.max((before.m[a] - mm[a]).abs());
                for b in 0..nc {
                    worst_eq = worst_eq.max((before.p[(a, b)] - pm[(a, b)]).abs());
                }
            }
            let (r1, d1) = update(&rx, &dx, &h, &y);
            let (pp, mp) = joint(&r1, &d1);
            let pe = &pp + &gf * (&pm - &pp) * &gf;
            let me = &mp + &gf * (&mm - &mp);
            rx = r1;
            dx = d1;
            let out = cons.rewrite_block(&mut rx, &mut dx, nc, &gamma, &before).expect("not skipped");
            // the rows below the calibration are untouched: the triangle stays a triangle
            for j in 0..n {
                for i in j + 1..n {
                    assert_eq!(rx[(i, j)], 0.0);
                }
            }
            let (pi, xi) = joint(&rx, &dx);
            worst_cov = worst_cov.max(maxabs((&pi - &p).as_slice())).max(maxabs((&xi - &x).as_slice()));
            worst_eq = worst_eq.max(maxabs((&pi - &pe).as_slice())).max(maxabs((&xi - &me).as_slice()));
            for a in 0..nc {
                worst_eq = worst_eq.max((out.m_new[a] - xi[a]).abs()).max((out.p_new_diag[a] - pi[(a, a)]).abs());
                worst_eq = worst_eq.max((out.m_plus[a] - mp[a]).abs()).max((out.p_plus[(a, a)] - pp[(a, a)]).abs());
            }
        }
        assert_eq!(cons.n_skip, 0);
        assert_eq!(cons.n_done, steps);
        assert_eq!(cons.n_retri, 0);
        assert!(worst_cov < tol(), "against the covariance form: largest difference {}", worst_cov);
        assert!(worst_eq < tol(), "against the partial-update equations: largest difference {}", worst_eq);
        if gamma_c == 1.0 {
            // the Schmidt filter: the considered columns keep their estimate
            assert!((x[1] - x0[1]).abs() < tol() && (x[3] - x0[3]).abs() < tol());
        }
    }
    #[test]
    fn schmidt_against_covariance_form() {
        against_covariance_form(1.0, 3);
    }
    #[test]
    fn partial_update_against_covariance_form() {
        against_covariance_form(0.6, 5);
    }

    /// Columns that no row involves (a frame's velocity and biases while its inertial factors are raw) take no part:
    /// the block with three such columns among the others gives the rewrite of the block without them; and the same
    /// block with its rows mixed by a reflection (not triangular any more) is triangularized again and gives the same
    /// information matrix and vector.
    #[test]
    fn columns_without_rows_take_no_part() {
        let (nc, nx) = (5, 6);
        let n = nc + nx;
        let gamma = vec![0.0, 1.0, 0.0, 0.7, 0.0];
        let mut g = Lcg(7);
        let rx0 = prior(&mut g, n);
        let dx0 = to_v(&g.vec(n));
        let h = g.mat(4, n);
        let y = g.vec(4);
        let before = Cons::snapshot_of(&rx0, &dx0, nc).unwrap();
        let (r1, d1) = update(&rx0, &dx0, &h, &y);
        let mut cons = Cons::default();
        let (mut ra, mut da) = (r1.clone(), d1.clone());
        cons.rewrite_block(&mut ra, &mut da, nc, &gamma, &before).expect("not skipped");
        // the same with empty columns (and rows) 7, 8 and 13 of 14
        let kp = n + 3;
        let zs = [7usize, 8, 13];
        let map: Vec<usize> = (0..kp).filter(|j| !zs.contains(j)).collect();
        assert_eq!(map.len(), n);
        let pad = |r: &M, d: &V| -> (M, V) {
            let mut rp = M::zeros(kp, kp);
            let mut dp = V::zeros(kp);
            for i in 0..n {
                for j in 0..n {
                    rp[(map[i], map[j])] = r[(i, j)];
                }
                dp[map[i]] = d[i];
            }
            (rp, dp)
        };
        let (q0, e0) = pad(&rx0, &dx0);
        let bp = Cons::snapshot_of(&q0, &e0, nc).expect("empty columns are not a rank defect");
        assert!(maxabs((&bp.p - &before.p).as_slice()) < tol() && maxabs((&bp.m - &before.m).as_slice()) < tol());
        let (mut rp, mut dp) = pad(&r1, &d1);
        cons.rewrite_block(&mut rp, &mut dp, nc, &gamma, &bp).expect("not skipped");
        assert_eq!(cons.n_retri, 0);
        let (ea, eb) = pad(&ra, &da);
        assert!(maxabs((to_d(&rp) - to_d(&ea)).as_slice()) < tol());
        assert!(maxabs((to_dv(&dp) - to_dv(&eb)).as_slice()) < tol());
        // the rows mixed by a reflection: the empty columns stay empty, the block is no longer triangular
        let (rq0, dq0) = pad(&r1, &d1);
        let v = g.mat(kp, 1);
        let hh = D::identity(kp, kp) - &v * v.transpose() * (2.0 / v.norm_squared());
        let mut rq = to_m(&(&hh * to_d(&rq0)));
        let mut dq = to_v(&(&hh * to_dv(&dq0)));
        cons.rewrite_block(&mut rq, &mut dq, nc, &gamma, &bp).expect("not skipped");
        assert_eq!(cons.n_retri, 1);
        assert_eq!(cons.n_skip, 0);
        let info = |r: &M, d: &V| -> (D, DV) {
            let r = to_d(r);
            let l = r.transpose() * &r;
            let e = r.transpose() * to_dv(d);
            (l, e)
        };
        let (la, ha) = info(&ea, &eb);
        let (lq, hq) = info(&rq, &dq);
        let sc = 1.0 + maxabs(la.as_slice()) + maxabs(ha.as_slice());
        assert!(maxabs((&la - &lq).as_slice()) < tol() * sc, "information matrix: {}", maxabs((&la - &lq).as_slice()));
        assert!(maxabs((&ha - &hq).as_slice()) < tol() * sc, "information vector: {}", maxabs((&ha - &hq).as_slice()));
        for &z in &zs {
            for i in 0..kp {
                assert_eq!(rq[(i, z)], 0.0);
                assert_eq!(rq[(z, i)], 0.0);
            }
        }
    }

    /// A column that rows involve but whose diagonal is zero (the joint is singular in a direction that moves the
    /// calibration: the weak column's coupling test fails): the rewrite is skipped and counted, the block is left as it
    /// was.
    #[test]
    fn rank_deficient_block_is_skipped_and_counted() {
        let (nc, n) = (3, 8);
        let mut g = Lcg(11);
        let rx0 = prior(&mut g, n);
        let dx0 = to_v(&g.vec(n));
        let before = Cons::snapshot_of(&rx0, &dx0, nc).unwrap();
        let mut rx = rx0.clone();
        rx[(5, 5)] = 0.0;
        let mut dx = dx0.clone();
        let (r_keep, d_keep) = (rx.clone(), dx.clone());
        assert!(Cons::snapshot_of(&rx, &dx, nc).is_err());
        let mut cons = Cons::default();
        assert!(cons.rewrite_block(&mut rx, &mut dx, nc, &[1.0, 0.0, 1.0], &before).is_none());
        assert_eq!(cons.n_skip, 1);
        assert_eq!(cons.n_done, 0);
        assert_eq!(rx, r_keep);
        assert_eq!(dx, d_keep);
        // a calibration column without a row is refused as well
        let mut rz = rx0.clone();
        for i in 0..n {
            rz[(i, 1)] = 0.0;
        }
        let mut dz = dx0.clone();
        assert!(cons.rewrite_block(&mut rz, &mut dz, nc, &[1.0, 0.0, 1.0], &before).is_none());
        assert_eq!(cons.n_skip, 2);
    }

    /// relative agreement expected of the weak-column tests (the reference has the null direction resolved by rounding)
    fn rtol() -> f64 {
        if crate::SINGLE {
            1e-3
        } else {
            1e-7
        }
    }
    /// the triangle of S (rows of a random block) with S's column `b` replaced by -(column `a`): every row involves the
    /// two only through x_a - x_b, so e_a + e_b is an exactly unconstrained direction of the block
    fn tied(g: &mut Lcg, n: usize, a: usize, b: usize) -> M {
        let mut s = g.mat(n + 3, n);
        for i in 0..n + 3 {
            s[(i, b)] = -s[(i, a)];
        }
        blk(&crate::qr::tri_qr(&to_m(&s)), 0, 0, n, n)
    }
    /// [r; w (e_a + e_b)'] triangularized (the weak prior row on the unconstrained direction), and its right-hand side
    fn with_prior(r: &M, d: &V, a: usize, b: usize, w: f64) -> (M, V) {
        let n = r.nrows();
        let mut s = M::zeros(n + 1, n + 1);
        set_blk(&mut s, 0, 0, r);
        for i in 0..n {
            s[(i, n)] = d[i];
        }
        s[(n, a)] = w as Real;
        s[(n, b)] = w as Real;
        let t = crate::qr::tri_qr(&s);
        (blk(&t, 0, 0, n, n), V::from_fn(n, |i, _| t[(i, n)]))
    }
    /// information matrix and vector of a block, in double
    fn info_of(r: &M, d: &V) -> (D, DV) {
        let r = to_d(r);
        (r.transpose() * &r, r.transpose() * to_dv(d))
    }

    /// An exactly unconstrained direction outside the calibration (columns 6 and 7 of 10 tied to each other only by
    /// their difference, the calibration 0..3 coupled to the other columns and to that difference): no skip, the weak
    /// column is counted, and the snapshot and the rewritten block agree with those of the same block with a weak prior
    /// row 1e-3 (e6 + e7)' added (on the null direction itself, so the limit is the value for any weight).
    #[test]
    fn unconstrained_direction_outside_the_calibration_is_left_free() {
        let (nc, n, a, b) = (3, 10, 6, 7);
        let gamma = vec![1.0, 0.0, 0.7];
        let w = 1e-3;
        let mut g = Lcg(13);
        let rx0 = tied(&mut g, n, a, b);
        let dx0 = to_v(&g.vec(n));
        // the weak column is there (the diagonal of column 7 is zero up to rounding)
        let t0 = prepare(&rx0, &dx0, nc).expect("prepared");
        assert!(t0.weak[b] && t0.weak.iter().filter(|&&x| x).count() == 1, "weak columns {:?}", t0.weak);
        let mut h = g.mat(4, n);
        for i in 0..4 {
            h[(i, b)] = -h[(i, a)];
        }
        let y = g.vec(4);
        let (r1, d1) = update(&rx0, &dx0, &h, &y);
        // the block as it is
        let before = Cons::snapshot_of(&rx0, &dx0, nc).expect("the unconstrained direction does not reach the calibration");
        assert!(before.weak.is_some());
        let mut cons = Cons::default();
        let (mut rw, mut dw) = (r1.clone(), d1.clone());
        let ow = cons.rewrite_block(&mut rw, &mut dw, nc, &gamma, &before).expect("not skipped");
        assert_eq!((cons.n_done, cons.n_skip, cons.n_weak), (1, 0, 1));
        assert!(cons.weak_worst < ctol(), "coupling ratio {}", cons.weak_worst);
        // the reference: the weak prior row on the direction
        let (q0, e0) = with_prior(&rx0, &dx0, a, b, w);
        let bref = Cons::snapshot_of(&q0, &e0, nc).expect("a block of full rank");
        assert!(bref.weak.is_none());
        let (q1, e1) = with_prior(&r1, &d1, a, b, w);
        let mut cref = Cons::default();
        let (mut rr, mut dr) = (q1.clone(), e1.clone());
        let oref = cref.rewrite_block(&mut rr, &mut dr, nc, &gamma, &bref).expect("not skipped");
        assert_eq!((cref.n_done, cref.n_skip, cref.n_weak), (1, 0, 0));
        let rel = |x: &[f64], y: &[f64]| -> f64 {
            let sc = 1.0 + maxabs(y);
            x.iter().zip(y).fold(0.0f64, |m, (p, q)| m.max((p - q).abs())) / sc
        };
        let e = rel(before.p.as_slice(), bref.p.as_slice()).max(rel(before.m.as_slice(), bref.m.as_slice()));
        eprintln!("weak test: snapshot {:e}", e);
        assert!(e < rtol(), "snapshot: relative difference {}", e);
        let e = rel(ow.p_plus.as_slice(), oref.p_plus.as_slice()).max(rel(ow.m_new.as_slice(), oref.m_new.as_slice())).max(rel(&ow.p_new_diag, &oref.p_new_diag));
        eprintln!("weak test: after the slide {:e}", e);
        assert!(e < rtol(), "marginal after the slide: relative difference {}", e);
        // the rewritten blocks: the same information once the prior row's is added to the weak one (the rewrite
        // changes only the calibration rows, which the prior row does not touch)
        let (mut lw, hw) = info_of(&rw, &dw);
        lw[(a, a)] += w * w;
        lw[(b, b)] += w * w;
        lw[(a, b)] += w * w;
        lw[(b, a)] += w * w;
        let (lr, hr) = info_of(&rr, &dr);
        let e = rel(lw.as_slice(), lr.as_slice()).max(rel(hw.as_slice(), hr.as_slice()));
        eprintln!("weak test: rewritten block {:e}, coupling ratio {:e}", e, cons.weak_worst);
        assert!(e < rtol(), "rewritten block: relative difference of the information {}", e);
    }

    /// An unconstrained direction that reaches the calibration: calibration column 1 has no row of its own (every row
    /// involves it only through x1 - x5), so e1 + e5 is free and the marginal of the calibration is not defined. The
    /// snapshot fails, the rewrite is skipped and counted, rx and dx are untouched.
    #[test]
    fn unconstrained_direction_into_the_calibration_is_skipped() {
        let (nc, n) = (3, 8);
        let mut g = Lcg(17);
        let rx0 = prior(&mut g, n);
        let dx0 = to_v(&g.vec(n));
        let before = Cons::snapshot_of(&rx0, &dx0, nc).unwrap();
        let mut rx = tied(&mut g, n, 1, 5);
        let mut dx = to_v(&g.vec(n));
        let t = prepare(&rx, &dx, nc).expect("prepared: the weak column is not a calibration column");
        assert!(t.weak[5]);
        assert!(Cons::snapshot_of(&rx, &dx, nc).is_err());
        let (r_keep, d_keep) = (rx.clone(), dx.clone());
        let mut cons = Cons::default();
        assert!(cons.rewrite_block(&mut rx, &mut dx, nc, &[1.0, 0.0, 1.0], &before).is_none());
        assert_eq!((cons.n_skip, cons.n_done, cons.n_weak), (1, 0, 0));
        assert_eq!(rx, r_keep);
        assert_eq!(dx, d_keep);
    }

    /// the leftover test of the setup: `ro` without a digit is the readout of camera 2, `ro1` is not
    #[test]
    fn tokens_are_blanked_as_cal_reads_them() {
        assert_eq!(blank("ro1 ro", "ro", true), "ro1   ");
        assert_eq!(blank("r0t0r1", "r0", false), "  t0r1");
        assert_eq!(blank("gmgm", "gm", false), "    ");
    }
}
