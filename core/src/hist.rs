//! Historical keyrigs (HIST=1; not in brk.cpp). report/reacquisition.md of the estimator directory.
//!
//! When the keyframe of the window is eliminated its pose is not: its 6 pose scalars stay dense variables (a
//! "historical keyrig"), with everything the dense block holds on them (the inertial chain from that frame to the
//! window is in the block to first order, with its columns on the gyroscope matrix and the biases); only its velocity
//! and biases go. The points hosted in it that are no longer observed stay hosted in it, held in ITS coordinates:
//! bearing and inverse distance in a chart fixed to the keyrig's body, with rows on the point (and the camera
//! calibration, HISTCALC). When such a
//! point is observed again, by its identifier (the simulation, tracks with gaps) or by the front end
//! (photo/track.rs), the observation is a raw factor between the observing frame, the point and the pose of the
//! keyrig that saw it first: a factor that spans everything in between. A full turn made in place thus ties the
//! frames after the turn to the keyrig before it, and what the dense block says of the turn in between (2 pi times
//! the scale of the gyroscope about the vertical) is corrected by it.
//!
//! Layout of the dense columns: [calibration (n_cal) | historical keyrigs (6 each, n_hc) | latents | frames].
//!
//!   keeping a point     (`hist_mark`, every slide) a point without raw observations that would be removed is kept
//!                       (`keep`) when its 3 rows determine it well enough with everything else fixed (HISTSIGB,
//!                       HISTSIGR); it stays hosted where it is.
//!   anchoring           (`hist_anchor_all`, when a new keyframe is made, before the old one is eliminated) the kept
//!                       points hosted in the old keyframe are re-expressed in its body frame (`bc`). Default
//!                       (HISTANCH=1, `hist_anchor_k`): each point is made again from that keyframe's own stored
//!                       observations of it (`Fr::kobs`): bearing and inverse distance from its stereo pair, or with one
//!                       camera the bearing and the present inverse distance with relative sd HISTRHOSD; its rows are
//!                       on the point and (HISTCALC=1) the camera calibration, with the errors of that keyframe's
//!                       pixels, and depend on no pose. HISTANCH=2: rows on the point alone holding its MARGINAL
//!                       uncertainty in that frame, R^-1 (I + C S C') R^-T (S the covariance of the dense variables,
//!                       C the point's columns after the change of chart); HISTANCH=0: the rows cut from every frame
//!                       but the host (a landmark fixed in the world, the filter grossly over-confident: simulation,
//!                       report section 4). Both are kept for the record. A point that fails the test is removed.
//!                       With HISTMOVE=1 (HISTANCH=2 only), when a keyrig of the same cell stands (see adoption), the
//!                       points are anchored in that keyrig instead.
//!   adoption            (`hist_wants`, `hist_adopt`, from `elim_frame`) a keyframe that leaves and hosts at least
//!                       HISTMINP anchored points becomes a historical keyrig, unless one of the same viewing-direction
//!                       cell (HISTCELL degrees of yaw, HISTPITCH of pitch) stands within HISTRAD metres: coverage of
//!                       the viewing directions at a place, one keyrig per cell, the older one stays (it spans more).
//!                       Its pose columns move behind the historical columns (a permutation), its velocity and biases
//!                       are eliminated as always.
//!   thinning            (`hist_manage`, every slide) keyrigs older than HISTAGE seconds, farther than HISTFAR metres
//!                       from the newest frame, or without points are removed (their 6 scalars are eliminated with the
//!                       policy POL, their points go); beyond HISTN keyrigs the most redundant one goes (of the closest
//!                       pair in position and viewing direction, the member with fewer points).
//!   gating              observations of points hosted in a historical keyrig are not gated by the residual after the
//!                       solve (HISTGATE=0): after a turn made with a wrong gyroscope scale they disagree with the
//!                       prediction by much more than the noise, and that disagreement is the information.
//!   re-hosted kept      (HISTREHOST=1, off by default; `hist_wants_rh`, `hist_orphans`, `hist_rk_limits`) the kept
//!   points              points of a keyframe that is not adopted keep their own block and change host with the others
//!                       while they wait to be found again (`Pt::rk`); the anchoring above is then done when the
//!                       keyframe leaves, on copies taken only when it is adopted. Limits: HISTREAGE, HISTFAR (from the
//!                       keyframe they were kept in), the keep test, HISTREMAX. The front end groups them by that
//!                       keyframe for its consensus (photo/track.rs `group_consensus`); no HISTGATE exemption.
//!   identification     (HISTID=1, off by default; front end, photo/track.rs `id_cands`, `id_step`, `id_resolve`) a
//!   with a live point   dormant point of a keyrig that the plain alignment did not find is aligned, with its own
//!                       template and warp, from the pixels of nearby live points of the same camera born after its
//!                       loss (HISTIDR, HISTIDK); a pair whose alignment ends near the live point's pixel (HISTIDD) in
//!                       HISTIDN consecutive frames with a steady offset from the prediction (HISTIDS) is a find that
//!                       enters the consensus with the plain finds; when accepted the live point is retired in that
//!                       frame (as a lost point that is not kept). The points of HISTREHOST take no part.
use crate::brk::Brk;
use crate::config::{env, env_str};
use crate::fmt::g6;
use crate::mat::*;
use crate::nav::*;
use crate::points::*;
use crate::prof::Tic;
use crate::qr::{FullPivLu3, Ldlt};
use crate::Real;
use std::io::Write;

#[derive(Clone, Debug, Default)]
pub struct HistRig {
    pub alive: bool,
    /// its pose (x.p, x.r; the other states are not used), linearization point, first of its 6 dense columns, the
    /// identifier and time of the frame it was
    pub fr: Fr,
    /// viewing direction (world): yaw and pitch of the mean optical axis of the cameras (rad)
    pub yaw: Real,
    pub pitch: Real,
    /// points it hosts (as of the last `hist_manage`), the last frame in which one was observed, frames with one
    pub npts: usize,
    pub last_re: i32,
    pub fr_re: i64,
    /// (MR=1) a matcher rig: a query frame of the match file (mr.rs)
    pub mr: bool,
    /// (PLACE, place.rs) a place rig: a place frame of the tracks file, and its "K" pixels by identifier (one per
    /// camera that saw the feature)
    pub place: bool,
    pub px: std::collections::BTreeMap<i32, Vec<Ob>>,
}

#[derive(Clone, Copy, Debug)]
pub struct HistOpts {
    pub on: bool,
    pub nmax: usize,
    pub min_pts: usize,
    pub max_pts: usize,
    pub cell: Real,
    pub pitch: Real,
    pub rad: Real,
    pub age: f64,
    pub far: Real,
    pub anch: i32,
    pub rho_sd: Real,
    pub mv: bool,
    pub sig_b: Real,
    pub sig_r: Real,
    pub gate: i32,
    pub dbg: bool,
    pub relin: bool,
    pub gap_min: i32,
    pub calc: bool,
    /// the parasitic-light shift of the keyframe's stored observations is evaluated again at the anchoring
    pub pls: bool,
    /// (front end) largest distance of an alignment from the prediction (px), smallest number of points found in a
    /// frame, largest distance of an offset from the median offset (px)
    pub max_d: Real,
    pub n_min: i32,
    pub cons: Real,
    /// (HISTNMIN2, front end; 0: off) a frame with fewer finds than `n_min` but at least `n_min2`: the finds within
    /// `cons` px of their median offset are accepted when that median is within `small` px (HISTSMALL) of the
    /// predictions (the pose is already tied to the keyrigs, e.g. by the finds of the frames before)
    pub n_min2: i32,
    pub small: Real,
    /// (HISTNBR, front end; 0: off) in a frame with too few finds for a consensus, a find within `nbr_d` px (HISTNBRD)
    /// of its prediction is accepted when at least `nbr_k` (HISTNBRK) live points tracked in its camera within
    /// `nbr_r` px (HISTNBR) of it were born no later than the frame the point was lost in (they were tracked while
    /// it was: the same piece of the scene is in view)
    pub nbr_r: Real,
    pub nbr_k: i32,
    pub nbr_d: Real,
    /// (HISTREHOST) the kept points of a keyframe that does not become a keyrig keep their block and are re-hosted
    /// while they wait to be found again; removed after `re_age` seconds unseen (HISTREAGE), at most `re_max` of them
    /// (HISTREMAX, the longest unseen go first)
    pub rehost: bool,
    pub re_age: f64,
    pub re_max: usize,
    /// (HISTID, front end) identification of a dormant point of a keyrig with a live point born after its loss: live
    /// points within `id_r` px of its prediction (HISTIDR), at most `id_k` tried per point and frame (HISTIDK), its
    /// alignment started at the live point's pixel accepted within `id_d` px of it (HISTIDD), in `id_n` consecutive
    /// frames (HISTIDN) with the offset from the prediction within `id_s` px of the first one's (HISTIDS)
    pub id: bool,
    pub id_r: Real,
    pub id_k: usize,
    pub id_d: Real,
    pub id_n: i32,
    pub id_s: Real,
}
impl Default for HistOpts {
    fn default() -> Self {
        HistOpts { on: false, nmax: 8, min_pts: 8, max_pts: 60, cell: 45.0, pitch: 0.0, rad: 2.0, age: 120.0, far: 10.0, anch: 1, rho_sd: 0.2, mv: false, sig_b: 0.01, sig_r: 1.0, gate: 0, dbg: false, relin: true, gap_min: 0, calc: true, pls: true, max_d: 12.0, n_min: 5, cons: 3.0, n_min2: 0, small: 1.5, nbr_r: 0.0, nbr_k: 2, nbr_d: 3.0, rehost: false, re_age: 10.0, re_max: 300, id: false, id_r: 20.0, id_k: 2, id_d: 1.5, id_n: 3, id_s: 2.0 }
    }
}

#[derive(Default)]
pub struct HistStats {
    pub n_adopt: i64,
    /// (HISTPLS) stored observations whose parasitic-light shift was evaluated again, sum of the changes (px)
    pub n_pls: i64,
    pub s_pls: f64,
    pub n_refused_cell: i64,
    pub n_drop: [i64; 4],
    pub n_kept: i64,
    pub n_anch: i64,
    pub n_stereo: i64,
    pub n_anch_fail: i64,
    pub n_moved: i64,
    pub n_removed: i64,
    pub n_reobs: i64,
    pub n_refound: i64,
    pub fr_reobs: i64,
    pub max_rigs: usize,
    pub sum_rigs: i64,
    pub sum_pts: i64,
    pub n_fr: i64,
    /// sums over the anchored points: sd of the bearing (rad), relative sd of the inverse distance
    pub sb_sum: f64,
    pub sr_sum: f64,
    /// (per re-acquisition: the first observation of a point of a keyrig after a gap) gap in frames, residual norm
    /// at the predicted state (whitened)
    pub gap_sum: f64,
    pub res_sum: f64,
    pub res_max: f64,
    /// (HISTREHOST) re-hosted kept points: made, removed by age, distance, the keep test, the template gone, the cap;
    /// found again, sum of their gaps (frames), observations of them (from the frame they are found again until they
    /// are kept again); sum over the slides and largest number waiting
    pub rk_made: i64,
    pub rk_drop: [i64; 5],
    pub rk_found: i64,
    pub rk_gap: i64,
    pub rk_obs: i64,
    pub rk_sum: i64,
    pub rk_max: usize,
}

#[derive(Default)]
pub struct Hist {
    pub o: HistOpts,
    pub rigs: Vec<HistRig>,
    pub st: HistStats,
    pub log: Option<std::io::BufWriter<std::fs::File>>,
}

impl Hist {
    pub fn n_alive(&self) -> usize {
        self.rigs.iter().filter(|r| r.alive).count()
    }
    /// current pose minus linearization point of every keyrig, into its dense columns
    pub fn delta(&self, dl: &mut V) {
        for r in self.rigs.iter().filter(|r| r.alive) {
            let d = boxminus(&r.fr.x, &r.fr.lin);
            dl.fixed_rows_mut::<6>(r.fr.col).copy_from(&d.fixed_rows::<6>(0));
        }
    }
    /// dense column j is gone
    pub fn shift_cols(&mut self, j: usize) {
        for r in self.rigs.iter_mut().filter(|r| r.alive) {
            if r.fr.col > j {
                r.fr.col -= 1;
            }
        }
    }
    pub fn save(&self) -> Vec<Nav> {
        self.rigs.iter().map(|r| r.fr.x).collect()
    }
    pub fn restore(&mut self, s: &[Nav]) {
        for (r, x) in self.rigs.iter_mut().zip(s) {
            r.fr.x = *x;
        }
    }
    /// the step of a solve on the poses of the keyrigs
    pub fn step(&mut self, ds: &[Real]) {
        for r in self.rigs.iter_mut().filter(|r| r.alive) {
            let c = r.fr.col;
            r.fr.x.p += V3::new(ds[c], ds[c + 1], ds[c + 2]);
            r.fr.x.r *= exp_r(&V3::new(ds[c + 3], ds[c + 4], ds[c + 5]));
        }
    }
    pub fn logln(&mut self, s: String) {
        if let Some(l) = self.log.as_mut() {
            let _ = writeln!(l, "{}", s);
        }
        if self.o.dbg {
            eprintln!("HIST {}", s);
        }
    }
}

fn wrap(a: Real) -> Real {
    let two_pi = 2.0 * crate::consts::PI;
    let mut x = a % two_pi;
    if x > crate::consts::PI {
        x -= two_pi;
    }
    if x < -crate::consts::PI {
        x += two_pi;
    }
    x
}

/// (HISTREHOST) the cap on the waiting re-hosted kept points: `wait` (time last seen, identifier) is put in the order
/// of removal (the longest unseen first, then by identifier) when it holds more than `max`; how many go
pub(crate) fn rk_over(wait: &mut [(f64, i32)], max: usize) -> usize {
    let over = wait.len().saturating_sub(max);
    if over > 0 {
        wait.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal).then(a.1.cmp(&b.1)));
    }
    over
}

/// where a point is anchored: a frame of the window, or a keyrig
#[derive(Clone, Copy, PartialEq)]
pub enum Anchor {
    Frame(usize),
    Rig(usize),
}

impl Win {
    /// yaw and pitch (world, z up) of the mean optical axis of cameras 0 and 1 seen from the state x
    pub fn view_dir(&self, x: &Nav) -> (Real, Real) {
        let ez = V3::new(0.0, 0.0, 1.0);
        let d = (x.r * (self.rc[0] * ez + self.rc[1] * ez)).normalize();
        (d.y.atan2(d.x), d.z.max(-1.0).min(1.0).asin())
    }
    /// is the state x in the viewing-direction cell of keyrig r (same place, same direction)?
    fn same_cell(&self, r: &HistRig, x: &Nav, yaw: Real, pitch: Real) -> bool {
        let o = &self.hist.o;
        if o.cell <= 0.0 {
            return false;
        }
        let rd = crate::consts::PI / 180.0;
        (r.fr.x.p - x.p).norm() < o.rad && wrap(r.yaw - yaw).abs() < 0.5 * o.cell * rd && (o.pitch <= 0.0 || (r.pitch - pitch).abs() < 0.5 * o.pitch * rd)
    }
    /// the keyrig of the cell of state x (the nearest), -1: none
    pub fn rig_of_cell(&self, x: &Nav) -> i32 {
        self.rig_of_cell_k(x, false)
    }
    /// the same among the ordinary keyrigs (mr false) or among the matcher rigs (mr true)
    pub fn rig_of_cell_k(&self, x: &Nav, mr: bool) -> i32 {
        let (yaw, pitch) = self.view_dir(x);
        let mut near: i32 = -1;
        let mut dn = Real::MAX;
        for (s, r) in self.hist.rigs.iter().enumerate() {
            if r.alive && r.mr == mr && !r.place && self.same_cell(r, x, yaw, pitch) {
                let d = (r.fr.x.p - x.p).norm();
                if d < dn {
                    dn = d;
                    near = s as i32;
                }
            }
        }
        near
    }
    /// (a point with 3 rows, no raw observations) do its rows determine it well enough to keep it? The standard
    /// deviations of its bearing and of its inverse distance with everything else fixed.
    pub fn hist_good(&self, p: &Pt) -> bool {
        if p.a.nrows() != 3 || p.a.ncols() != self.ld + self.k || self.ld != 3 {
            return false;
        }
        let o = &self.hist.o;
        let rk = M3::from_fn(|i, j| p.a[(i, j)]);
        let lu = FullPivLu3::new(&rk);
        if !(lu.rcond() > crate::prec!(1e-9, 1e-5)) {
            return false;
        }
        let (mut sb, mut sr): (Real, Real) = (0.0, 0.0);
        for c in 0..3 {
            let mut e = V3::zeros();
            e[c] = 1.0;
            let v = lu.solve(&e); // column c of Rk^-1
            sb += v[0] * v[0] + v[1] * v[1];
            sr += v[2] * v[2];
        }
        let rho = p.lin[2].abs().max(0.05);
        sb.sqrt() < o.sig_b && sr.sqrt() < o.sig_r * rho
    }
    /// the state of an anchor
    fn anchor_x(&self, a: Anchor) -> &Nav {
        match a {
            Anchor::Frame(i) => &self.fr[i].x,
            Anchor::Rig(s) => &self.hist.rigs[s].fr.x,
        }
    }
    fn anchor_col(&self, a: Anchor) -> usize {
        match a {
            Anchor::Frame(i) => self.fr[i].col,
            Anchor::Rig(s) => self.hist.rigs[s].fr.col,
        }
    }
    /// The point (parameters f in the chart `ra` of the host state xo: fixed in the world, or in the host's body with
    /// `bc`) in the body chart `rn` of the state xn: (u, v, rho) there.
    #[allow(clippy::too_many_arguments)]
    fn to_body_chart(&self, f: &V3, ra: &M3, bc: bool, hcam: usize, xo: &Nav, xn: &Nav, rn: &M3) -> V3 {
        let ro = if bc { xo.r * ra } else { *ra };
        let (co, cn) = (xo.p + xo.r * self.tc[hcam], xn.p + xn.r * self.tc[hcam]);
        let y = (xn.r * rn).transpose() * (ro * V3::new(f[0], f[1], 1.0) + f[2] * (co - cn));
        V3::new(y.x / y.z, y.y / y.z, f[2] / y.z)
    }
    /// A kept point (3 rows, no raw observations, hosted in `from`) is anchored in `to`: held in the body chart of
    /// that frame or keyrig, with rows on the point alone that carry its marginal covariance there. `s`: the
    /// covariance of the dense variables (K x K). False: its uncertainty there fails the test (nothing is changed).
    pub fn hist_anchor(&self, p: &mut Pt, from: Anchor, to: Anchor, s: &M, dl: &V, st: &mut HistStats) -> bool {
        let (ld, k) = (self.ld, self.k);
        if p.a.nrows() != 3 || p.a.ncols() != ld + k {
            return false;
        }
        // its value from its rows at the present dense estimates
        let rk = M3::from_fn(|i, j| p.a[(i, j)]);
        let lu = FullPivLu3::new(&rk);
        if !(lu.rcond() > crate::prec!(1e-9, 1e-5)) {
            return false;
        }
        let cd = p.a.columns(ld, k) * dl;
        let mut dv = lu.solve(&(V3::new(p.d[0], p.d[1], p.d[2]) - V3::new(cd[0], cd[1], cd[2])));
        if p.logr {
            dv[2] = p.lin[2] * ((dv[2] / p.lin[2]).exp() - 1.0);
        }
        let mut f = p.lin + dv;
        f[2] = self.cfg.rho_min.max(self.cfg.rho_max.min(f[2]));
        let (xo, xn) = (*self.anchor_x(from), *self.anchor_x(to));
        // the new chart: its axis along the point as seen from the new origin
        let ro = if p.bc { xo.r * p.ra } else { p.ra };
        let (co, cn) = (xo.p + xo.r * self.tc[p.hcam], xn.p + xn.r * self.tc[p.hcam]);
        let dir = ro * V3::new(f[0], f[1], 1.0) + f[2] * (co - cn);
        if !(dir.norm() > 1e-9) {
            return false;
        }
        let rn = xn.r.transpose() * Win::chart_for(&dir);
        let fnew = self.to_body_chart(&f, &p.ra, p.bc, p.hcam, &xo, &xn, &rn);
        if !(fnew[2] > 0.0) || !fnew.iter().all(|v| v.is_finite()) {
            return false;
        }
        // Jacobians of the new parameters by the old ones (A) and by the poses of the two anchors (central
        // differences at the present estimates)
        let h = crate::prec!(1e-6, 4e-3);
        let same = from == to;
        let mut a = M3::zeros();
        let mut bo = nalgebra::SMatrix::<Real, 3, 6>::zeros();
        let mut bn = nalgebra::SMatrix::<Real, 3, 6>::zeros();
        for c in 0..3 {
            let mut e = V3::zeros();
            e[c] = h;
            let d = (self.to_body_chart(&(f + e), &p.ra, p.bc, p.hcam, &xo, &xn, &rn) - self.to_body_chart(&(f - e), &p.ra, p.bc, p.hcam, &xo, &xn, &rn)) / (2.0 * h);
            a.set_column(c, &d);
        }
        for c in 0..6 {
            let mut e = [0.0 as Real; 15];
            e[c] = h;
            let (xp, xm) = (boxplus(&xo, &e), {
                e[c] = -h;
                boxplus(&xo, &e)
            });
            e[c] = h;
            let (np_, nm_) = (boxplus(&xn, &e), {
                e[c] = -h;
                boxplus(&xn, &e)
            });
            if same {
                let d = (self.to_body_chart(&f, &p.ra, p.bc, p.hcam, &xp, &xp, &rn) - self.to_body_chart(&f, &p.ra, p.bc, p.hcam, &xm, &xm, &rn)) / (2.0 * h);
                bo.set_column(c, &d);
            } else {
                let d = (self.to_body_chart(&f, &p.ra, p.bc, p.hcam, &xp, &xn, &rn) - self.to_body_chart(&f, &p.ra, p.bc, p.hcam, &xm, &xn, &rn)) / (2.0 * h);
                bo.set_column(c, &d);
                let d = (self.to_body_chart(&f, &p.ra, p.bc, p.hcam, &xo, &np_, &rn) - self.to_body_chart(&f, &p.ra, p.bc, p.hcam, &xo, &nm_, &rn)) / (2.0 * h);
                bn.set_column(c, &d);
            }
        }
        let ai = match a.try_inverse() {
            Some(x) => x,
            None => return false,
        };
        // rows on the new parameters: R D A^-1 dq' + (C - R D A^-1 B) dx = d (D: the rows are on the deviation of
        // the point as `pdev` has it)
        let mut rd = rk;
        let pj = self.pdev_j(p, f[2]);
        for i in 0..3 {
            rd[(i, 2)] *= pj;
        }
        let rnew = rd * ai;
        let mut c2 = cols(&p.a, ld, k);
        sub_blk(&mut c2, 0, self.anchor_col(from), &dynm(&(rnew * bo)));
        if !same {
            sub_blk(&mut c2, 0, self.anchor_col(to), &dynm(&(rnew * bn)));
        }
        // marginal covariance of the new parameters: R'^-1 (I + C' S C'^T) R'^-T
        let csc = &c2 * s * c2.transpose();
        let mid = M3::identity() + M3::from_fn(|i, j| csc[(i, j)]);
        let ri = match rnew.try_inverse() {
            Some(x) => x,
            None => return false,
        };
        let cov = ri * mid * ri.transpose();
        let (sb, sr) = ((cov[(0, 0)] + cov[(1, 1)]).max(0.0).sqrt(), cov[(2, 2)].max(0.0).sqrt() / fnew[2].abs().max(0.05));
        if !(sb < self.hist.o.sig_b && sr < self.hist.o.sig_r) {
            st.n_anch_fail += 1;
            return false;
        }
        let info = match cov.try_inverse() {
            Some(x) => 0.5 * (x + x.transpose()),
            None => return false,
        };
        let ch = match info.cholesky() {
            Some(c) => c,
            None => return false,
        };
        let up = ch.l().transpose();
        p.ra = rn;
        p.bc = true;
        p.anch = true;
        p.f = fnew;
        p.moved = false;
        self.set_lin(p, &fnew);
        p.a = M::zeros(3, ld + k);
        for i in 0..3 {
            for j in 0..3 {
                p.a[(i, j)] = up[(i, j)];
            }
        }
        p.d = V::zeros(3);
        p.ca = cn;
        st.n_anch += 1;
        st.sb_sum += f64::from(sb);
        st.sr_sum += f64::from(sr);
        true
    }
    /// (HISTANCH=1) A kept point hosted in the keyframe ki of the window is anchored there from that keyframe's own
    /// observations of it (`obs`: one per camera that saw it): bearing and inverse distance in a chart fixed to the
    /// keyframe's body, from the stereo pair of observations (or, seen by one camera, its bearing from that
    /// observation and its inverse distance from the present estimate with the relative standard deviation
    /// HISTRHOSD). The rows are on the point alone, and their errors are those of the pixels of that keyframe: they
    /// do not depend on any pose. False: no solution, or it fails the test.
    pub fn hist_anchor_k(&self, p: &mut Pt, ki: usize, obs: &[Ob], dl: &V, st: &mut HistStats) -> bool {
        let (ld, k) = (self.ld, self.k);
        if p.a.nrows() != 3 || p.a.ncols() != ld + k || p.bc {
            return false;
        }
        let rk = M3::from_fn(|i, j| p.a[(i, j)]);
        let lu = FullPivLu3::new(&rk);
        if !(lu.rcond() > crate::prec!(1e-9, 1e-5)) {
            return false;
        }
        let cd = p.a.columns(ld, k) * dl;
        let mut dv = lu.solve(&(V3::new(p.d[0], p.d[1], p.d[2]) - V3::new(cd[0], cd[1], cd[2])));
        if p.logr {
            dv[2] = p.lin[2] * ((dv[2] / p.lin[2]).exp() - 1.0);
        }
        let mut f = p.lin + dv;
        f[2] = self.cfg.rho_min.max(self.cfg.rho_max.min(f[2]));
        let x = self.fr[ki].x;
        let dir = p.ra * V3::new(f[0], f[1], 1.0);
        let rn = x.r.transpose() * Win::chart_for(&dir);
        let mut q = self.to_body_chart(&f, &p.ra, false, p.hcam, &x, &x, &rn);
        if !(q[2] > 0.0) || !q.iter().all(|v| v.is_finite()) {
            return false;
        }
        let stereo = obs.len() >= 2 && obs.iter().any(|o| o.cam != obs[0].cam);
        let t = Pt { ra: rn, hcam: p.hcam, bc: true, hi: ki as i32, host: self.fr[ki].id, ..Default::default() };
        let rho_prior = q[2];
        let mut jm = M::zeros(2 * obs.len() + 1, 3);
        for it in 0..5 {
            let (mut hh, mut gg) = (M3::zeros(), V3::zeros());
            for (i, o) in obs.iter().enumerate() {
                let mut jac = ObsJac::zeros();
                let r = match self.obs_res_at(&x, o, &t, &q, Some(&x), &self.tc, JF, Some(&mut jac)) {
                    Some(r) => r,
                    None => return false,
                };
                let mut jf = jac.jf;
                if !stereo {
                    jf[(0, 2)] = 0.0;
                    jf[(1, 2)] = 0.0;
                }
                hh += jf.transpose() * jf;
                gg += jf.transpose() * r;
                for c in 0..3 {
                    jm[(2 * i, c)] = jf[(0, c)];
                    jm[(2 * i + 1, c)] = jf[(1, c)];
                }
            }
            if it == 4 {
                break;
            }
            if !stereo {
                hh[(2, 2)] += 1.0;
            }
            let dq = match hh.try_inverse() {
                Some(hi) => -(hi * gg),
                None => return false,
            };
            q += dq;
            q[2] = self.cfg.rho_min.max(self.cfg.rho_max.min(q[2]));
        }
        if !stereo {
            q[2] = rho_prior;
            jm[(2 * obs.len(), 2)] = 1.0 / (self.hist.o.rho_sd * rho_prior).max(1e-6);
        }
        // the rows at the solution, with their columns on the calibration of the cameras (HISTCALC=0: without)
        let no = obs.len();
        let mut tm = M::zeros(2 * no + 1, 3 + k);
        for (i, o) in obs.iter().enumerate() {
            let mut jac = ObsJac::zeros();
            if self.obs_res_at(&x, o, &t, &q, Some(&x), &self.tc, JF | JX | JC | JH, Some(&mut jac)).is_none() {
                return false;
            }
            for c in 0..3 {
                tm[(2 * i, c)] = jm[(2 * i, c)];
                tm[(2 * i + 1, c)] = jm[(2 * i + 1, c)];
            }
            if !self.hist.o.calc {
                continue;
            }
            if self.cal_col[o.cam] >= 0 {
                set_s(&mut tm, 2 * i, 3 + self.cal_col[o.cam] as usize, &jac.jc);
            }
            let jx3: M23 = jac.jx.fixed_view::<2, 3>(0, 0).into_owned();
            let jh3: M23 = jac.jh.fixed_view::<2, 3>(0, 0).into_owned();
            if self.cal_t[o.cam] >= 0 {
                add_s(&mut tm, 2 * i, 3 + self.cal_t[o.cam] as usize, &(jx3 * x.r));
            }
            if self.cal_t[p.hcam] >= 0 {
                add_s(&mut tm, 2 * i, 3 + self.cal_t[p.hcam] as usize, &(jh3 * x.r));
            }
            if self.x.nk > 0 && o.gi != crate::calx::NOGZ && self.x.cal_k[o.cam] >= 0 {
                let (nk, ck) = (self.x.nk, 3 + self.x.cal_k[o.cam] as usize);
                let (g0, g1) = self.x.gz_rows(&self.fr[ki], o);
                for c in 0..nk {
                    let (j0, j1) = o.wcol_neg(g0[c], g1[c]);
                    tm[(2 * i, ck + c)] = j0;
                    tm[(2 * i + 1, ck + c)] = j1;
                }
            }
        }
        if !stereo {
            // (seen by one camera: no column of the row on the inverse distance but that one)
            for i in 0..2 * no {
                tm[(i, 2)] = 0.0;
            }
        }
        tm[(2 * no, 2)] = jm[(2 * no, 2)];
        let piv = crate::qr::partial_qr(&mut tm, 3, crate::prec!(1e-11, 1e-5));
        if piv < 3 {
            return false;
        }
        let jm = tm;
        let up = M3::from_fn(|i, j| if j >= i { jm[(i, j)] } else { 0.0 });
        let ui = match up.try_inverse() {
            Some(u) => u,
            None => return false,
        };
        let cov = ui * ui.transpose();
        let (sb, sr) = ((cov[(0, 0)] + cov[(1, 1)]).max(0.0).sqrt(), cov[(2, 2)].max(0.0).sqrt() / q[2].abs().max(0.05));
        if !(sb < self.hist.o.sig_b && sr < self.hist.o.sig_r) {
            st.n_anch_fail += 1;
            return false;
        }
        p.ra = rn;
        p.bc = true;
        p.anch = true;
        p.f = q;
        self.set_lin(p, &q);
        p.a = M::zeros(3, ld + k);
        for i in 0..3 {
            for j in i..3 {
                p.a[(i, j)] = up[(i, j)];
            }
            for j in 0..k {
                p.a[(i, ld + j)] = jm[(i, 3 + j)];
            }
        }
        // (zero residual at the present estimates)
        p.d = p.a.columns(ld, k) * dl;
        p.ca = x.p + x.r * self.tc[p.hcam];
        st.n_anch += 1;
        st.n_stereo += stereo as i64;
        st.sb_sum += f64::from(sb);
        st.sr_sum += f64::from(sr);
        true
    }
    /// (HISTANCH=1) the stored observations of the point `id` (p) in the keyframe ki (`Fr::kobs`), their
    /// parasitic-light shift evaluated again at the present estimates (HISTPLS)
    pub fn kobs_of(&self, id: i32, ki: usize, p: &Pt, st: &mut HistStats) -> Vec<Ob> {
        let mut obs: Vec<Ob> = Vec::new();
        let f = &self.fr[ki];
        let refresh = self.hist.o.pls && self.pls.on && !f.pls.is_empty() && f.kc.len() == f.kobs.len();
        let tab = if refresh && self.pls.int > 0 { self.pls_tab(f.id, &f.x) } else { crate::rs::RsTab::default() };
        for (k, o) in f.kobs.iter().enumerate() {
            if o.id != id {
                continue;
            }
            let mut o = *o;
            if refresh && o.pi != crate::pls::NOPLS && (o.pi as usize) < f.pls.len() {
                let (c, _, _, _, _) = self.pls_eval(f, &f.x, &tab, &o, &f.pls[o.pi as usize], Some(p));
                o.z += f.kc[k] - c;
                st.n_pls += 1;
                st.s_pls += ((f.kc[k] - c).norm() * self.pls.px_z) as f64;
            }
            obs.push(o);
        }
        obs
    }
    /// (MR=1, mr.rs) A NEW point hosted in the keyrig `slot`, from that rig's own pixels `obs` (one camera,
    /// or the stereo pair with `stereo`): bearing and inverse distance in a chart fixed to the rig's body, as
    /// `hist_anchor_k` does for a keyframe's stored observations. With one camera the inverse distance has the prior
    /// rho0 with relative sd `rho_sd`; with two the pair determines it (None when its uncertainty fails HISTSIGR).
    /// The rows are on the point and on the camera extrinsics (HISTCALC); the intrinsics states are not given
    /// columns here (a rig has no intrinsics entries). None: no solution, or the bearing fails HISTSIGB.
    pub fn hist_anchor_px(&self, slot: usize, obs: &[Ob], rho0: Real, rho_sd: Real, stereo: bool, dl: &V) -> Option<Pt> {
        let (ld, k) = (self.ld, self.k);
        if ld != 3 || obs.is_empty() || (stereo && (obs.len() < 2 || obs[1].cam == obs[0].cam)) {
            return None;
        }
        let rig = &self.hist.rigs[slot];
        let x = rig.fr.x;
        let hcam = obs[0].cam;
        let m = self.cam.unproject(&obs[0].z);
        let dir = x.r * (self.rc[hcam] * m);
        let rn = x.r.transpose() * Win::chart_for(&dir);
        let t = Pt { ra: rn, hcam, bc: true, hi: -1, hh: slot as i32, host: rig.fr.id, ..Default::default() };
        let mut q = V3::new(0.0, 0.0, rho0);
        let no = obs.len();
        let mut jm = M::zeros(2 * no + 1, 3);
        for it in 0..5 {
            let (mut hh, mut gg) = (M3::zeros(), V3::zeros());
            for (i, o) in obs.iter().enumerate() {
                let mut jac = ObsJac::zeros();
                let r = self.obs_res_at(&x, o, &t, &q, Some(&x), &self.tc, JF, Some(&mut jac))?;
                let mut jf = jac.jf;
                if !stereo {
                    jf[(0, 2)] = 0.0;
                    jf[(1, 2)] = 0.0;
                }
                hh += jf.transpose() * jf;
                gg += jf.transpose() * r;
                for c in 0..3 {
                    jm[(2 * i, c)] = jf[(0, c)];
                    jm[(2 * i + 1, c)] = jf[(1, c)];
                }
            }
            if it == 4 {
                break;
            }
            if !stereo {
                hh[(2, 2)] += 1.0;
            }
            let dq = -(hh.try_inverse()? * gg);
            q += dq;
            q[2] = self.cfg.rho_min.max(self.cfg.rho_max.min(q[2]));
        }
        if !stereo {
            q[2] = rho0;
            jm[(2 * no, 2)] = 1.0 / (rho_sd * rho0).max(1e-6);
        }
        let mut tm = M::zeros(2 * no + 1, 3 + k);
        for (i, o) in obs.iter().enumerate() {
            let mut jac = ObsJac::zeros();
            self.obs_res_at(&x, o, &t, &q, Some(&x), &self.tc, JF | JX | JC | JH, Some(&mut jac))?;
            for c in 0..3 {
                tm[(2 * i, c)] = jm[(2 * i, c)];
                tm[(2 * i + 1, c)] = jm[(2 * i + 1, c)];
            }
            if !self.hist.o.calc {
                continue;
            }
            if self.cal_col[o.cam] >= 0 {
                set_s(&mut tm, 2 * i, 3 + self.cal_col[o.cam] as usize, &jac.jc);
            }
            let jx3: M23 = jac.jx.fixed_view::<2, 3>(0, 0).into_owned();
            let jh3: M23 = jac.jh.fixed_view::<2, 3>(0, 0).into_owned();
            if self.cal_t[o.cam] >= 0 {
                add_s(&mut tm, 2 * i, 3 + self.cal_t[o.cam] as usize, &(jx3 * x.r));
            }
            if self.cal_t[hcam] >= 0 {
                add_s(&mut tm, 2 * i, 3 + self.cal_t[hcam] as usize, &(jh3 * x.r));
            }
        }
        if !stereo {
            for i in 0..2 * no {
                tm[(i, 2)] = 0.0;
            }
        }
        tm[(2 * no, 2)] = jm[(2 * no, 2)];
        let piv = crate::qr::partial_qr(&mut tm, 3, crate::prec!(1e-11, 1e-5));
        if piv < 3 {
            return None;
        }
        let up = M3::from_fn(|i, j| if j >= i { tm[(i, j)] } else { 0.0 });
        let ui = up.try_inverse()?;
        let cov = ui * ui.transpose();
        let (sb, sr) = ((cov[(0, 0)] + cov[(1, 1)]).max(0.0).sqrt(), cov[(2, 2)].max(0.0).sqrt() / q[2].abs().max(0.05));
        if !(sb < self.hist.o.sig_b) || (stereo && !(sr < self.hist.o.sig_r)) || !q.iter().all(|v| v.is_finite()) {
            return None;
        }
        let mut p = Pt { ra: rn, hcam, bc: true, anch: true, hi: -1, hh: slot as i32, host: rig.fr.id, adm: true, tri: true, ..Default::default() };
        p.f = q;
        self.set_lin(&mut p, &q);
        p.a = M::zeros(3, ld + k);
        for i in 0..3 {
            for j in i..3 {
                p.a[(i, j)] = up[(i, j)];
            }
            for j in 0..k {
                p.a[(i, ld + j)] = tm[(i, 3 + j)];
            }
        }
        // (zero residual at the present estimates)
        p.d = p.a.columns(ld, k) * dl;
        p.ca = x.p + x.r * self.tc[hcam];
        Some(p)
    }
    /// (HISTANCH=0, for comparison) the rows of a kept point are cut from every dense column but the host's pose and
    /// the camera calibration: the other variables are taken at their present values
    pub fn hist_cut(&self, p: &mut Pt, hc: usize, dl: &V) {
        let (m, ld, k) = (p.a.nrows(), self.ld, self.k);
        if m == 0 || p.a.ncols() != ld + k {
            return;
        }
        let ncp = self.x.n_cal_p.max((0..crate::MAXCAM).map(|c| (self.cal_col[c].max(self.cal_t[c]) + 3).max(0) as usize).max().unwrap_or(0));
        for c in 0..k {
            if c < ncp || (c >= hc && c < hc + 6) {
                continue;
            }
            let x = dl[c];
            for i in 0..m {
                let v = p.a[(i, ld + c)];
                if v != 0.0 {
                    p.d[i] -= v * x;
                    p.a[(i, ld + c)] = 0.0;
                }
            }
        }
        p.anch = true;
    }
    /// A point held in the body chart of its host (a frame of the window) goes back to a chart fixed in the world
    /// (it is observed again and its host leaves without becoming a keyrig): the columns of its rows on the host's
    /// attitude change by R D dq/dtheta.
    pub fn hist_unbody(&self, p: &mut Pt, dl: &V) {
        if !p.bc || p.hi < 0 {
            return;
        }
        let hf = &self.fr[p.hi as usize];
        let (ld, k, m) = (self.ld, self.k, p.a.nrows());
        let x = hf.x;
        let raw = x.r * p.ra;
        if m > 0 && p.a.ncols() == ld + k && hf.blk {
            // body parameters as a function of the host's attitude with the world direction fixed:
            // m' ~ ra' exp(-dth) ra m: dq/dth = [[1,0,-u],[0,1,-v],[0,0,-rho]] ra' [ra m]x
            let mv = V3::new(p.lin[0], p.lin[1], 1.0);
            let g = p.ra.transpose() * skew(&(p.ra * mv));
            let t = M3::new(1.0, 0.0, -p.lin[0], 0.0, 1.0, -p.lin[1], 0.0, 0.0, -p.lin[2]);
            let jth = t * g;
            let eold = p.a.columns(0, 3) * self.pdev(p, &p.f) + p.a.columns(ld, k) * dl - &p.d;
            let pj = self.pdev_j(p, p.lin[2]);
            let mut add = M::zeros(m, 3);
            for i in 0..m {
                let r = [p.a[(i, 0)], p.a[(i, 1)], p.a[(i, 2)] * pj];
                for j in 0..3 {
                    add[(i, j)] = r[0] * jth[(0, j)] + r[1] * jth[(1, j)] + r[2] * jth[(2, j)];
                }
            }
            // (world-chart parameters dq_w = dq_b - J dth: R dq_b = R dq_w + R J dth)
            add_blk(&mut p.a, 0, ld + hf.col + 3, &add);
            p.d = p.a.columns(0, 3) * self.pdev(p, &p.f) + p.a.columns(ld, k) * dl - eold;
        }
        p.ra = raw;
        p.bc = false;
        p.anch = false;
    }
}

impl Brk {
    /// HIST and its switches (environment), after the calibration columns are set up
    pub fn hist_setup(&mut self) -> Result<(), i32> {
        let mut o = HistOpts { on: env("HIST", 0.0) > 0.0, ..Default::default() };
        if !o.on {
            if env("HISTID", 0.0) > 0.0 {
                eprintln!("HISTID=1 needs HIST=1");
                return Err(1);
            }
            return Ok(());
        }
        o.nmax = env("HISTN", o.nmax as Real) as i32 as usize;
        o.min_pts = env("HISTMINP", o.min_pts as Real) as i32 as usize;
        o.max_pts = env("HISTPMAX", o.max_pts as Real) as i32 as usize;
        o.cell = env("HISTCELL", o.cell);
        o.pitch = env("HISTPITCH", o.pitch);
        o.rad = env("HISTRAD", o.rad);
        o.age = f64::from(env("HISTAGE", o.age as Real));
        o.far = env("HISTFAR", o.far);
        o.anch = env("HISTANCH", 1.0) as i32;
        o.rho_sd = env("HISTRHOSD", o.rho_sd);
        o.mv = env("HISTMOVE", 0.0) > 0.0;
        o.sig_b = env("HISTSIGB", o.sig_b);
        o.sig_r = env("HISTSIGR", o.sig_r);
        o.gate = env("HISTGATE", 0.0) as i32;
        o.dbg = env("HISTDBG", 0.0) > 0.0;
        o.relin = env("HISTRELIN", 1.0) > 0.0;
        o.gap_min = env("HISTGAPMIN", 0.0) as i32;
        o.calc = env("HISTCALC", 1.0) > 0.0;
        o.pls = env("HISTPLS", 1.0) > 0.0;
        o.max_d = env("HISTMAXD", o.max_d);
        o.n_min = env("HISTNMIN", o.n_min as Real) as i32;
        o.cons = env("HISTCONS", o.cons);
        o.n_min2 = env("HISTNMIN2", 0.0) as i32;
        o.small = env("HISTSMALL", o.small);
        o.nbr_r = env("HISTNBR", 0.0);
        o.nbr_k = env("HISTNBRK", o.nbr_k as Real) as i32;
        o.nbr_d = env("HISTNBRD", o.nbr_d);
        if o.n_min2 > 0 || o.nbr_r > 0.0 {
            eprintln!(
                "HIST: frames with fewer finds than {} (HISTNMIN): HISTNMIN2 {} (0: off), accepted when their median offset is within {} px (HISTSMALL); HISTNBR {} px (0: off), a find within {} px (HISTNBRD) of its prediction with at least {} (HISTNBRK) live points near it born before its loss",
                o.n_min,
                o.n_min2,
                g6(o.small),
                g6(o.nbr_r),
                g6(o.nbr_d),
                o.nbr_k
            );
        }
        o.rehost = env("HISTREHOST", 0.0) > 0.0;
        o.re_age = f64::from(env("HISTREAGE", o.re_age as Real));
        o.re_max = env("HISTREMAX", o.re_max as Real).max(0.0) as usize;
        if o.rehost && o.anch != 1 {
            eprintln!("HISTREHOST=1 needs HISTANCH=1");
            return Err(1);
        }
        o.id = env("HISTID", 0.0) > 0.0;
        o.id_r = env("HISTIDR", o.id_r);
        o.id_k = env("HISTIDK", o.id_k as Real).max(0.0) as usize;
        o.id_d = env("HISTIDD", o.id_d);
        o.id_n = (env("HISTIDN", o.id_n as Real) as i32).max(1);
        o.id_s = env("HISTIDS", o.id_s);
        let c = &self.w.cfg;
        if !c.host || c.lift || self.w.ld != 3 || c.body_chart {
            eprintln!("HIST needs host-relative points (HOST=1), no lifted points, no BODYCHART");
            return Err(1);
        }
        #[cfg(feature = "cuda")]
        if crate::gpu::on() {
            eprintln!("HIST is not supported on the GPU paths");
            return Err(1);
        }
        self.w.hist.o = o;
        self.w.hist.log = env_str("HISTLOG").and_then(|v| std::fs::File::create(v).ok()).map(std::io::BufWriter::new);
        eprintln!(
            "HIST: historical keyrigs, at most {} (cell {} deg yaw{} within {} m; kept {} s, {} m), points per keyrig {}..{}, kept when sd bearing < {} rad and inverse distance < {} x; anchored {} move {} gate {}",
            o.nmax,
            g6(o.cell),
            if o.pitch > 0.0 { format!(", {} deg pitch", g6(o.pitch)) } else { String::new() },
            g6(o.rad),
            g6(o.age),
            g6(o.far),
            o.min_pts,
            o.max_pts,
            g6(o.sig_b),
            g6(o.sig_r),
            o.anch,
            o.mv as i32,
            o.gate
        );
        if o.rehost {
            eprintln!(
                "HISTREHOST: the kept points of a keyframe that does not become a keyrig keep their block and are re-hosted while they wait to be found again (anchoring decided when the keyframe leaves); removed after {} s unseen, farther than {} m from where they were kept, or failing the keep test; at most {} (the longest unseen go first); found again by groups of at least {} per keyframe they were kept in",
                g6(o.re_age as Real),
                g6(o.far),
                o.re_max,
                o.n_min
            );
        }
        if o.id {
            eprintln!(
                "HISTID: a dormant point of a keyrig not found by plain alignment is identified with a live point born after its loss: live points of the same camera within {} px of its prediction, nearest first, at most {} per point and frame; its alignment started at the live point's pixel accepted within {} px of it, in {} consecutive frames with the offset from the prediction within {} px of the first one's; then it takes part in the consensus and, when accepted, the live point is retired",
                g6(o.id_r),
                o.id_k,
                g6(o.id_d),
                o.id_n,
                g6(o.id_s)
            );
        }
        Ok(())
    }
    #[inline]
    pub fn hist_on(&self) -> bool {
        self.w.hist.o.on
    }
    /// (every slide, before the points without observations are removed) the points that are kept to be observed
    /// again: `keep`. A point that is observed again is an ordinary point while it is.
    pub fn hist_mark(&mut self) {
        if !self.hist_on() {
            return;
        }
        let back_id = self.w.fr.back().unwrap().id;
        let w = &self.w;
        let ph = &self.ph;
        let mut n_new = 0;
        let rh = w.hist.o.rehost;
        for (id, p) in self.pt.iter_mut() {
            if !p.refs.is_empty() {
                p.keep = false;
                p.seen = p.refs.iter().map(|r| w.fr[r.fi].id).max().unwrap_or(back_id);
                if rh {
                    // (HISTREHOST) observed: an ordinary point again
                    p.rk = -1;
                    if let Some(r) = p.refs.iter().max_by_key(|r| w.fr[r.fi].id) {
                        p.seen_t = w.fr[r.fi].t;
                    }
                }
                continue;
            }
            let lim = if self.causal && *id < ph.id0 { back_id - 1 } else { back_id };
            if p.keep || p.a.nrows() == 0 || self.last_fr[*id as usize] > lim {
                continue;
            }
            // (PLACE, place.rs) a point of a place rig is not kept: a later row makes it again from the rig's pixel
            if self.place.is_pt(*id) {
                continue;
            }
            // (it would be removed now) kept if it is hosted (a frame of the window, or a keyrig) and good enough;
            // with the front end: only a point whose template is kept can be found again
            if ph.mode != 0 && !ph.is_dorm(*id) {
                continue;
            }
            if (p.hh >= 0 || p.hi >= 0) && w.hist_good(p) {
                p.keep = true;
                n_new += 1;
                p.rkf = false;
            }
        }
        self.w.hist.st.n_kept += n_new;
    }
    /// (from `slide`, when a new keyframe has been made and nothing has been eliminated yet in this slide) the kept
    /// points hosted in the keyframes older than it, and the points of keyrigs that were observed again and are
    /// lost again, are anchored: see the head of the file.
    pub fn hist_anchor_all(&mut self, new_kf: usize) {
        // (HISTREHOST: a keyframe's kept points are anchored when it leaves and becomes a keyrig, `hist_wants_rh`)
        if !self.hist_on() || self.w.hist.o.rehost {
            return;
        }
        let w = &self.w;
        let mode = w.hist.o.anch;
        let want = |p: &Pt| p.keep && !p.anch && p.refs.is_empty() && p.a.nrows() == 3 && ((p.hh >= 0 && mode == 2) || (p.hh < 0 && (mode != 1 || !p.bc) && p.hi >= 0 && (p.hi as usize) != new_kf && w.fr[p.hi as usize].kf));
        let ids: Vec<i32> = self.pt.iter().filter(|(_, p)| want(p)).map(|(id, _)| *id).collect();
        if ids.is_empty() {
            return;
        }
        let _t = Tic::new("b:hist:anchor");
        self.build_refs();
        if mode == 1 {
            // from the observations of the keyframe itself
            let dl = self.w.dense_delta();
            let mut st = std::mem::take(&mut self.w.hist.st);
            let mut gone = Vec::new();
            for id in &ids {
                let p = self.pt.get_mut(id).unwrap();
                let ki = p.hi as usize;
                let obs = self.w.kobs_of(*id, ki, p, &mut st);
                if obs.is_empty() || !self.w.hist_anchor_k(p, ki, &obs, &dl, &mut st) {
                    gone.push(*id);
                }
            }
            for id in gone {
                self.pt.remove(&id);
                st.n_removed += 1;
            }
            self.w.hist.st = st;
            self.build_refs();
            return;
        }
        if mode == 0 {
            // (HISTANCH=0) the cut
            let kfs: Vec<usize> = self.w.fr.iter().enumerate().filter(|(hi, f)| f.kf && *hi != new_kf).map(|(hi, _)| hi).collect();
            for hi in kfs {
                self.ensure_blk(hi);
            }
            let dl = self.w.dense_delta();
            for id in &ids {
                let p = self.pt.get_mut(id).unwrap();
                let hc = if p.hh >= 0 { self.w.hist.rigs[p.hh as usize].fr.col } else { self.w.fr[p.hi as usize].col };
                self.w.hist_cut(p, hc, &dl);
            }
            return;
        }
        // the covariance of the dense variables from the normal equations of the whole window at the present
        // estimates (what the linearization leaves in the points is put back)
        self.layout();
        let sv: Vec<(M3, V3, Real, Real)> = self.pt.values().map(|p| (p.minv, p.bp, p.sr, p.c0)).collect();
        let cost = self.sv.buf.cost;
        let (mut h, _g) = self.linearize(0.0);
        self.sv.buf.cost = cost;
        for (p, s) in self.pt.values_mut().zip(sv) {
            p.minv = s.0;
            p.bp = s.1;
            p.sr = s.2;
            p.c0 = s.3;
        }
        let (n, k) = (self.w.n, self.w.k);
        for a in 0..n {
            h[(a, a)] += crate::prec!(1e-9, 1e-5);
        }
        let mut e = M::zeros(n, k);
        for a in 0..k {
            e[(a, a)] = 1.0;
        }
        let s = blk(&Ldlt::new(&h).solve(&e), 0, 0, k, k);
        if !s.iter().all(|v| v.is_finite()) {
            return;
        }
        let dl = self.w.dense_delta();
        // (HISTMOVE) the keyrig of the cell of each old keyframe, if one stands
        let mv = self.w.hist.o.mv;
        let cell_rig: Vec<i32> = self.w.fr.iter().map(|f| if mv && f.kf { self.w.rig_of_cell(&f.x) } else { -1 }).collect();
        let mut st = std::mem::take(&mut self.w.hist.st);
        let mut gone = Vec::new();
        for id in &ids {
            let p = self.pt.get_mut(id).unwrap();
            let from = if p.hh >= 0 { Anchor::Rig(p.hh as usize) } else { Anchor::Frame(p.hi as usize) };
            let mut to = from;
            if let Anchor::Frame(i) = from {
                if cell_rig[i] >= 0 {
                    to = Anchor::Rig(cell_rig[i] as usize);
                }
            }
            if self.w.hist_anchor(p, from, to, &s, &dl, &mut st) {
                if let (Anchor::Frame(_), Anchor::Rig(sl)) = (from, to) {
                    p.host = self.w.hist.rigs[sl].fr.id;
                    p.hh = sl as i32;
                    p.hi = -1;
                    st.n_moved += 1;
                }
            } else {
                gone.push(*id);
            }
        }
        for id in gone {
            self.pt.remove(&id);
            st.n_removed += 1;
        }
        self.w.hist.st = st;
        // (points were removed: the lists and the layout of the window again)
        self.build_refs();
    }
    /// The keyframe fi is about to be eliminated: does it become a historical keyrig? (call before `rehost_all`)
    pub fn hist_wants(&mut self, fi: usize) -> bool {
        if !self.hist_on() || !self.w.fr[fi].kf || !self.w.fr[fi].blk {
            return false;
        }
        self.mr.pending = -1;
        if self.mr.is_query(self.w.fr[fi].id) && self.w.rig_of_cell_k(&self.w.fr[fi].x, true) < 0 {
            // a query frame becomes a matcher rig unless one of its cell stands (the older one stays);
            // otherwise the rules of an ordinary keyframe apply
            self.mr.pending = self.w.fr[fi].id;
            return true;
        }
        if self.place.on {
            // (PLACE, place.rs) a place frame becomes a place rig unless the file has retired it already;
            // otherwise the rules of an ordinary keyframe apply
            self.place.pending = -1;
            let fid = self.w.fr[fi].id;
            if self.place.is_frame(fid) {
                if !self.place.retired.contains(&fid) {
                    self.place.pending = fid;
                    return true;
                }
                self.place.st.not_adopted += 1;
            }
        }
        if self.w.hist.o.nmax == 0 {
            return false;
        }
        if self.w.hist.o.rehost {
            return self.hist_wants_rh(fi);
        }
        let n = self.pt.values().filter(|p| p.hh < 0 && p.hi == fi as i32 && (p.anch || p.bc) && p.refs.is_empty()).count();
        let x = self.w.fr[fi].x;
        // (one keyrig per cell of viewing directions at a place: the older one stays, it spans more)
        if self.w.rig_of_cell(&x) >= 0 {
            self.w.hist.st.n_refused_cell += 1;
            return false;
        }
        n >= self.w.hist.o.min_pts
    }
    /// (HISTREHOST) `hist_wants` with the anchoring decided here: the keyframe fi is refused by the cell rule first;
    /// otherwise its kept points (not those re-hosted from older keyframes) are anchored on copies (`hist_anchor_k`,
    /// as `hist_anchor_all` does at a new keyframe without the switch), and only when at least HISTMINP succeed are the
    /// copies taken (the points that fail are removed, as there). A keyframe that is not adopted leaves every kept
    /// point with its own block (`hist_orphans`).
    fn hist_wants_rh(&mut self, fi: usize) -> bool {
        let x = self.w.fr[fi].x;
        if self.w.rig_of_cell(&x) >= 0 {
            self.w.hist.st.n_refused_cell += 1;
            return false;
        }
        let h = fi as i32;
        let n0 = self.pt.values().filter(|p| p.hh < 0 && p.hi == h && (p.anch || p.bc) && p.refs.is_empty()).count();
        let ids: Vec<i32> = self.pt.iter().filter(|(_, p)| p.hh < 0 && p.hi == h && p.keep && !p.anch && !p.bc && p.rk < 0 && p.refs.is_empty() && p.a.nrows() == 3).map(|(id, _)| *id).collect();
        let min = self.w.hist.o.min_pts;
        if n0 + ids.len() < min {
            return false;
        }
        let _t = Tic::new("b:hist:anchor");
        let dl = self.w.dense_delta();
        let mut st = HistStats::default();
        let mut made: Vec<Option<Pt>> = Vec::with_capacity(ids.len());
        for id in &ids {
            let p = &self.pt[id];
            let obs = self.w.kobs_of(*id, fi, p, &mut st);
            let mut q = p.clone();
            let ok = !obs.is_empty() && self.w.hist_anchor_k(&mut q, fi, &obs, &dl, &mut st);
            made.push(if ok { Some(q) } else { None });
        }
        if n0 + made.iter().filter(|q| q.is_some()).count() < min {
            return false;
        }
        let hs = &mut self.w.hist.st;
        hs.n_pls += st.n_pls;
        hs.s_pls += st.s_pls;
        hs.n_anch += st.n_anch;
        hs.n_stereo += st.n_stereo;
        hs.n_anch_fail += st.n_anch_fail;
        hs.sb_sum += st.sb_sum;
        hs.sr_sum += st.sr_sum;
        let mut removed = false;
        for (id, q) in ids.iter().zip(made) {
            match q {
                Some(q) => *self.pt.get_mut(id).unwrap() = q,
                None => {
                    self.pt.remove(id);
                    self.w.hist.st.n_removed += 1;
                    removed = true;
                }
            }
        }
        if removed {
            self.build_refs();
        }
        true
    }
    /// (from `elim_frame`, before `rehost_all`) the kept points of the keyframe fi that do not stay with it are
    /// removed: all of them when it does not become a keyrig, those not anchored when it does. A point held in its
    /// body chart that is observed again goes back to the world chart when the keyframe does not become a keyrig.
    /// (HISTREHOST: when it does not become a keyrig its kept points stay, with their blocks, and move to the new host
    /// with the others (`rehost_all_h`); the points re-hosted from older keyframes move on in either case.)
    pub fn hist_orphans(&mut self, fi: usize, adopt: bool) {
        let rh = self.w.hist.o.rehost;
        let ids: Vec<i32> = self.pt.iter().filter(|(_, p)| p.hh < 0 && p.hi == fi as i32 && p.keep && p.refs.is_empty() && !(adopt && (p.anch || p.bc)) && !(rh && p.rk >= 0)).map(|(id, _)| *id).collect();
        if rh && !adopt {
            let f = &self.w.fr[fi];
            let (kid, kp, t) = (f.id, f.x.p, f.t);
            for id in &ids {
                let p = self.pt.get_mut(id).unwrap();
                p.rk = kid;
                p.rkp = kp;
                p.rkf = false;
                if !p.seen_t.is_finite() {
                    p.seen_t = t;
                }
            }
            self.w.hist.st.rk_made += ids.len() as i64;
        } else {
            for id in &ids {
                self.pt.remove(id);
            }
            self.w.hist.st.n_removed += ids.len() as i64;
        }
        if !adopt && self.pt.values().any(|p| p.hh < 0 && p.hi == fi as i32 && p.bc) {
            self.ensure_blk(fi);
            let dl = self.w.dense_delta();
            let w = &self.w;
            for p in self.pt.values_mut() {
                if p.hh < 0 && p.hi == fi as i32 && p.bc {
                    w.hist_unbody(p, &dl);
                }
            }
        }
    }
    /// The keyframe fi becomes a historical keyrig (instead of `elim_states`): its inertial factor to the next frame
    /// and its observations are rows already. Its pose columns move behind the historical columns; its velocity and
    /// biases are eliminated; the points held in its body chart stay hosted in it.
    pub fn hist_adopt(&mut self, fi: usize) {
        let _t = Tic::new("b:hist:adopt");
        let (k, dst) = (self.w.k, self.w.n_cal + self.w.n_hc);
        let gcol = self.w.fr[fi].col;
        assert!(self.w.fr[fi].blk && gcol >= dst + self.w.n_lat);
        let order: Vec<usize> = (0..dst).chain(gcol..gcol + 6).chain(dst..gcol).chain(gcol + 6..k).collect();
        self.permute_cols(&order);
        self.w.n_hc += 6;
        let f = &self.w.fr[fi];
        let (yaw, pitch) = self.w.view_dir(&f.x);
        let mut rig = HistRig { alive: true, yaw, pitch, last_re: -1, ..Default::default() };
        rig.mr = self.mr.o.on && self.mr.pending == f.id;
        self.mr.pending = -1;
        rig.place = self.place.on && self.place.pending == f.id;
        if self.place.on {
            self.place.pending = -1;
        }
        rig.fr = Fr { id: f.id, t: f.t, x: f.x, lin: f.lin, blk: true, kf: true, cls: true, col: dst, ..Default::default() };
        // (velocity and biases of a keyrig are not states: zero deviation)
        rig.fr.lin.v = rig.fr.x.v;
        rig.fr.lin.ba = rig.fr.x.ba;
        rig.fr.lin.bg = rig.fr.x.bg;
        let slot = match self.w.hist.rigs.iter().position(|r| !r.alive) {
            Some(s) => {
                self.w.hist.rigs[s] = rig;
                s
            }
            None => {
                self.w.hist.rigs.push(rig);
                self.w.hist.rigs.len() - 1
            }
        };
        // its points: those held in its body chart; of the ones without observations the best max_pts by the
        // determinant of their rows (the rest is removed)
        let mut mine: Vec<(Real, i32)> = Vec::new();
        let mut n = 0;
        for (id, p) in self.pt.iter_mut() {
            if p.hh < 0 && p.hi == fi as i32 && (p.bc || p.anch) {
                if p.refs.is_empty() && p.a.nrows() == 3 {
                    mine.push(((p.a[(0, 0)] * p.a[(1, 1)] * p.a[(2, 2)]).abs(), *id));
                } else {
                    p.hh = slot as i32;
                    p.hi = -1;
                    n += 1;
                }
            }
        }
        mine.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(std::cmp::Ordering::Equal).then(a.1.cmp(&b.1)));
        let max_pts = self.w.hist.o.max_pts;
        for (q, (_, id)) in mine.iter().enumerate() {
            if q >= max_pts {
                self.pt.remove(id);
                self.w.hist.st.n_removed += 1;
                continue;
            }
            let p = self.pt.get_mut(id).unwrap();
            p.hh = slot as i32;
            p.hi = -1;
            n += 1;
        }
        self.w.hist.rigs[slot].npts = n;
        if self.w.hist.rigs[slot].mr {
            self.mr.st.rigs_adopted += 1;
        } else if self.w.hist.rigs[slot].place {
            self.place_adopted(slot);
        } else {
            self.w.hist.st.n_adopt += 1;
        }
        let (id, t) = (self.w.fr[fi].id, self.w.fr[fi].t);
        let na = self.w.hist.n_alive();
        self.w.hist.logln(format!("adopt frame {} t {} slot {} points {} yaw {} pitch {} alive {}", id, crate::fmt::g(t, 12), slot, n, g6(yaw.to_degrees()), g6(pitch.to_degrees()), na));
        // velocity and biases of the frame: eliminated (exact when no point holds them, else the policy POL)
        let vb: Vec<usize> = (gcol + 6..gcol + 15).collect();
        self.elim_scalars(&vb, 1);
        self.erase_frame(fi);
    }
    /// A keyrig is removed: its points go, its 6 scalars are eliminated (policy POL for the points coupled to them).
    /// why: 0 age, 1 distance, 2 no points, 3 thinning
    pub fn hist_drop(&mut self, slot: usize, why: usize) {
        let _t = Tic::new("b:hist:drop");
        // (RTS, rts.rs) the record of the keyrig: its 6 scalars leave. (Here rather than at the three calls in
        // `hist_manage`, the only caller: one place for every way a keyrig is eliminated)
        if self.rts.on {
            self.rts_keyrig(slot);
        }
        let ids: Vec<i32> = self.pt.iter().filter(|(_, p)| p.hh == slot as i32).map(|(id, _)| *id).collect();
        for id in &ids {
            self.pt.remove(id);
        }
        // (observations of its points still on the frames go with them)
        if !ids.is_empty() {
            for f in self.w.fr.iter_mut() {
                f.obs.retain(|o| ids.binary_search(&o.id).is_err());
            }
        }
        let col = self.w.hist.rigs[slot].fr.col;
        let (id, fr_re) = (self.w.hist.rigs[slot].fr.id, self.w.hist.rigs[slot].fr_re);
        let was_place = self.w.hist.rigs[slot].place;
        if was_place {
            self.place_dropped(slot);
        }
        self.w.hist.rigs[slot].alive = false;
        // (the columns are ordinary dense columns for the elimination: `shift_cols` moves the others up and counts
        //  the historical columns down)
        let cols: Vec<usize> = (col..col + 6).collect();
        self.elim_scalars(&cols, 1);
        if !was_place {
            self.w.hist.st.n_drop[why] += 1;
        }
        let back = self.w.fr.back().map(|f| f.id).unwrap_or(-1);
        self.w.hist.logln(format!("drop frame {} slot {} why {} at {} points {} frames observed again {}", id, slot, ["age", "far", "empty", "thin"][why], back, ids.len(), fr_re));
        self.refs_fresh = false;
    }
    /// (every slide, at its end) thinning of the keyrigs, statistics
    pub fn hist_manage(&mut self) {
        if !self.hist_on() {
            return;
        }
        let (t, pos, back) = match self.w.fr.back() {
            Some(f) => (f.t, f.x.p, f.id),
            None => return,
        };
        if self.ph.mode != 0 {
            // (front end) points of keyrigs whose template is gone cannot be found again: removed
            let gone: Vec<i32> = self.pt.iter().filter(|(id, p)| p.hh >= 0 && p.refs.is_empty() && !self.ph.pp.contains_key(*id) && !self.mr.is_pt(**id) && !self.place.is_pt(**id)).map(|(id, _)| *id).collect();
            for id in &gone {
                self.pt.remove(id);
            }
            self.w.hist.st.n_removed += gone.len() as i64;
        }
        if self.w.hist.o.rehost {
            self.hist_rk_limits(t, &pos);
        }
        let nr = self.w.hist.rigs.len();
        let mut cnt = vec![0usize; nr];
        let mut act = vec![false; nr];
        for p in self.pt.values() {
            if p.hh >= 0 {
                cnt[p.hh as usize] += 1;
                act[p.hh as usize] = act[p.hh as usize] || !p.refs.is_empty();
            }
        }
        let o = self.w.hist.o;
        let mut drop: Vec<(usize, usize)> = Vec::new();
        for (s, r) in self.w.hist.rigs.iter_mut().enumerate() {
            if !r.alive {
                continue;
            }
            r.npts = cnt[s];
            if act[s] {
                r.fr_re += 1;
                r.last_re = back;
            }
            if r.place {
                // (PLACE, place.rs) a place rig goes by its own rule only (`place_retire`, below)
            } else if cnt[s] == 0 && !r.mr {
                drop.push((s, 2));
            } else if act[s] {
                // (a keyrig whose points are being observed is not removed)
            } else if t - r.fr.t > o.age {
                drop.push((s, 0));
            } else if (r.fr.x.p - pos).norm() > o.far {
                drop.push((s, 1));
            }
        }
        for (s, why) in drop {
            self.hist_drop(s, why);
        }
        self.place_retire();
        while self.w.hist.rigs.iter().filter(|r| r.alive && !r.mr && !r.place).count() > o.nmax {
            // the most redundant keyrig: of the closest pair (position / HISTRAD + viewing direction / cell) the
            // member with fewer points; keyrigs being observed stay
            let rd = crate::consts::PI / 180.0;
            let cell = if o.cell > 0.0 { o.cell * rd } else { 45.0 * rd };
            let rg = &self.w.hist.rigs;
            let mut best: Option<(Real, usize)> = None;
            for a in 0..rg.len() {
                for b in a + 1..rg.len() {
                    if !rg[a].alive || !rg[b].alive || rg[a].mr || rg[b].mr || rg[a].place || rg[b].place {
                        continue;
                    }
                    let d = (rg[a].fr.x.p - rg[b].fr.x.p).norm() / o.rad.max(1e-3) + wrap(rg[a].yaw - rg[b].yaw).abs() / cell;
                    let lose = if act[a] && !act[b] {
                        b
                    } else if act[b] && !act[a] {
                        a
                    } else if rg[a].npts < rg[b].npts {
                        a
                    } else {
                        b
                    };
                    if act[lose] {
                        continue;
                    }
                    if best.map(|x| d < x.0).unwrap_or(true) {
                        best = Some((d, lose));
                    }
                }
            }
            match best {
                Some((_, s)) => self.hist_drop(s, 3),
                None => break,
            }
        }
        if self.mr.o.on {
            // at most MRN matcher rigs: the oldest one not being observed goes
            loop {
                let rg = &self.w.hist.rigs;
                if rg.iter().filter(|r| r.alive && r.mr).count() <= self.mr.o.n {
                    break;
                }
                let old = (0..rg.len()).filter(|&s| rg[s].alive && rg[s].mr && !act[s]).min_by(|&a, &b| rg[a].fr.t.partial_cmp(&rg[b].fr.t).unwrap_or(std::cmp::Ordering::Equal));
                match old {
                    Some(s) => self.hist_drop(s, 3),
                    None => break,
                }
            }
        }
        let st = &mut self.w.hist.st;
        let na = self.w.hist.rigs.iter().filter(|r| r.alive).count();
        st.max_rigs = st.max_rigs.max(na);
        st.sum_rigs += na as i64;
        st.sum_pts += self.pt.values().filter(|p| p.hh >= 0).count() as i64;
        st.n_fr += 1;
        if act.iter().any(|x| *x) {
            st.fr_reobs += 1;
        }
    }
    /// (HISTREHOST, from `hist_manage`) the re-hosted kept points that wait (`rk`, kept, no raw observations): removed
    /// when the front end has dropped their template, when they fail the keep test (`hist_good`) with their rows of
    /// now, when unseen for more than HISTREAGE seconds, when the keyframe they were kept in is farther than HISTFAR
    /// from the newest frame (`pos`, time t); beyond HISTREMAX the longest unseen go
    fn hist_rk_limits(&mut self, t: f64, pos: &V3) {
        let o = self.w.hist.o;
        let tpl = self.ph.mode != 0;
        let mut gone: Vec<(i32, usize)> = Vec::new();
        let mut wait: Vec<(f64, i32)> = Vec::new();
        for (id, p) in self.pt.iter() {
            if p.rk < 0 || !p.keep || !p.refs.is_empty() {
                continue;
            }
            let why = if tpl && !self.ph.pp.contains_key(id) {
                3
            } else if !self.w.hist_good(p) {
                2
            } else if t - p.seen_t > o.re_age {
                0
            } else if (p.rkp - pos).norm() > o.far {
                1
            } else {
                wait.push((p.seen_t, *id));
                continue;
            };
            gone.push((*id, why));
        }
        let over = rk_over(&mut wait, o.re_max);
        gone.extend(wait[..over].iter().map(|x| (x.1, 4)));
        let st = &mut self.w.hist.st;
        for (id, why) in &gone {
            self.pt.remove(id);
            st.rk_drop[*why] += 1;
        }
        let n = wait.len() - over;
        st.rk_sum += n as i64;
        st.rk_max = st.rk_max.max(n);
        if !gone.is_empty() {
            self.refs_fresh = false;
        }
    }
    /// (from `add_frame`, for the first observation of a point of a keyrig after a gap) statistics of the
    /// re-acquisitions; `r`: the whitened residual at the predicted state
    pub fn hist_seen_again(&mut self, id: i32, frame: i32, r: Option<V2>) {
        let p = &self.pt[&id];
        if p.hh < 0 {
            return;
        }
        let slot = p.hh as usize;
        let gap = frame - p.seen;
        let h = &mut self.w.hist;
        h.st.n_refound += 1;
        h.st.gap_sum += f64::from(gap);
        let rn = r.map(|r| f64::from(r.norm())).unwrap_or(-1.0);
        if rn >= 0.0 {
            h.st.res_sum += rn;
            h.st.res_max = h.st.res_max.max(rn);
        }
        let rid = h.rigs[slot].fr.id;
        self.pt.get_mut(&id).unwrap().re_fr = frame;
        let h = &mut self.w.hist;
        h.logln(format!("refound frame {} point {} rig {} slot {} gap {} res {}", frame, id, rid, slot, gap, g6(rn)));
    }
    /// the final log line
    pub fn hist_report(&mut self) {
        if !self.hist_on() {
            return;
        }
        let h = &mut self.w.hist;
        let st = &h.st;
        let nf = st.n_fr.max(1) as f64;
        let na = st.n_anch.max(1) as f64;
        if st.n_pls > 0 {
            eprintln!("  historical keyrigs: parasitic-light shift of the stored observations evaluated again at the anchoring: {} observations, mean change {} px", st.n_pls, g6(st.s_pls / st.n_pls as f64));
        }
        eprintln!(
            "  historical keyrigs: adopted {} (refused: a keyrig of the same cell stands {}), removed by age {} distance {} no points {} thinning {}, alive at the end {} (mean {}, max {}); points kept {}, anchored {} (seen by two cameras {}; sd bearing {} mrad, inverse distance {} %; failed the test {}; into a standing keyrig {}), removed {}, mean hosted {}; points found again {} (mean gap {} frames, residual at the prediction mean {} max {}), observations of points of keyrigs {}, frames with one {}",
            st.n_adopt,
            st.n_refused_cell,
            st.n_drop[0],
            st.n_drop[1],
            st.n_drop[2],
            st.n_drop[3],
            h.rigs.iter().filter(|r| r.alive).count(),
            g6(st.sum_rigs as f64 / nf),
            st.max_rigs,
            st.n_kept,
            st.n_anch,
            st.n_stereo,
            g6(1e3 * st.sb_sum / na),
            g6(100.0 * st.sr_sum / na),
            st.n_anch_fail,
            st.n_moved,
            st.n_removed,
            g6(st.sum_pts as f64 / nf),
            st.n_refound,
            g6(st.gap_sum / st.n_refound.max(1) as f64),
            g6(st.res_sum / st.n_refound.max(1) as f64),
            g6(st.res_max),
            st.n_reobs,
            st.fr_reobs
        );
        if h.o.rehost {
            let r = &self.ph.hr_stat;
            eprintln!(
                "  historical keyrigs: HISTREHOST: re-hosted kept points made {}, removed by age {} distance {} the keep test {} template gone {} the cap {}, waiting (mean {}, max {}); tried by the front end {} (point-frames), aligned {}, accepted by consensus {} (groups with a consensus {}); found again {} (mean gap {} frames), observations of them {}",
                st.rk_made,
                st.rk_drop[0],
                st.rk_drop[1],
                st.rk_drop[2],
                st.rk_drop[3],
                st.rk_drop[4],
                g6(st.rk_sum as f64 / nf),
                st.rk_max,
                r[0],
                r[1],
                r[2],
                r[3],
                st.rk_found,
                g6(st.rk_gap as f64 / st.rk_found.max(1) as f64),
                st.rk_obs
            );
        }
        if h.o.id {
            let (r, g, e) = (&self.ph.hi_stat, &self.ph.hi_gap, &self.ph.hi_fail);
            let hs = |b: &[i64; 6]| format!("<10 {}, 10-19 {}, 20-49 {}, 50-99 {}, 100-299 {}, >=300 {}", b[0], b[1], b[2], b[3], b[4], b[5]);
            eprintln!(
                "  historical keyrigs: HISTID: pairs considered {}, alignments at a live point's pixel {} (refused: projection/warp {}, off image or failed {}, zncc {}, moved too far {}, no information {}; ended farther than HISTIDD from the live point {}), accepted by appearance {}, pairs that reached the persistence {} (live point taken by another point {}), identified (accepted by the consensus) {} (mean offset from the prediction {} px; refused: too few finds in the frame {}, off the median {}), live points retired {}; finds by frames since the loss: by plain alignment {}; by identification {}",
                r[0],
                r[1],
                e[0],
                e[1],
                e[2],
                e[3],
                e[4],
                e[5],
                r[2],
                r[3],
                r[4],
                r[5],
                g6(self.ph.hi_off / r[5].max(1) as f64),
                r[7],
                r[8],
                r[6],
                hs(&g[0]),
                hs(&g[1])
            );
        }
        if let Some(l) = h.log.as_mut() {
            let _ = l.flush();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::Config;
    use crate::nav::{exp_r, Inertial};
    fn rnd(s: &mut u64) -> Real {
        *s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((*s >> 11) as Real) / ((1u64 << 53) as Real) - 0.5
    }
    fn window(s: &mut u64, kb: bool) -> Win {
        let mut v3 = |sc: Real| V3::new(sc * rnd(s), sc * rnd(s), sc * rnd(s));
        let mut cfg = Config::defaults();
        cfg.host = true;
        let mut w = Win::new(&Data::default(), cfg, Inertial::new(9.81));
        w.cam.kb = kb;
        w.cam.sigma = 0.3;
        for c in 0..2 {
            w.rc[c] = exp_r(&v3(0.3));
            w.tc[c] = v3(0.1);
        }
        w.cal_col = [0, 6, -1, -1, -1, -1, -1, -1];
        w.cal_t = [3, 9, -1, -1, -1, -1, -1, -1];
        w.n_cal = 12;
        w.k = 12 + 6 + 15;
        for i in 0..2 {
            let mut f = Fr { id: 10 + i, blk: true, col: 18, ..Default::default() };
            f.x.r = exp_r(&v3(0.4));
            f.x.p = v3(0.3);
            f.lin = f.x;
            w.fr.push_back(f);
        }
        // a keyrig (columns 12..18)
        let mut rig = HistRig { alive: true, ..Default::default() };
        rig.fr = Fr { id: 3, blk: true, kf: true, col: 12, ..Default::default() };
        rig.fr.x.r = exp_r(&v3(0.5));
        rig.fr.x.p = v3(0.4);
        rig.fr.lin = rig.fr.x;
        w.hist.rigs.push(rig);
        w.n_hc = 6;
        w.hist.o.on = true;
        w
    }
    /// (HISTREHOST) the cap: nothing goes up to the limit; beyond it the longest unseen go, ties by identifier
    #[test]
    fn rk_cap_order() {
        let mut w = vec![(3.0, 7), (1.0, 9), (2.0, 4), (1.0, 2)];
        let keep = w.clone();
        assert_eq!(rk_over(&mut w, 4), 0);
        assert_eq!(w, keep);
        assert_eq!(rk_over(&mut w, 10), 0);
        assert_eq!(rk_over(&mut w, 1), 3);
        let ids: Vec<i32> = w[..3].iter().map(|x| x.1).collect();
        assert_eq!(ids, vec![2, 9, 4]);
        assert_eq!(w[3].1, 7);
        let mut e: Vec<(f64, i32)> = Vec::new();
        assert_eq!(rk_over(&mut e, 0), 0);
        let mut z = vec![(5.0, 1)];
        assert_eq!(rk_over(&mut z, 0), 1);
    }
    /// the Jacobians of an observation of a point of a keyrig against central differences
    #[test]
    fn keyrig_jacobians() {
        let mut s = 11u64;
        for case in 0..4 {
            let mut w = window(&mut s, case % 2 == 1);
            let mut v3 = |sc: Real| V3::new(sc * rnd(&mut s), sc * rnd(&mut s), sc * rnd(&mut s));
            let p = Pt { ra: exp_r(&v3(0.3)), hcam: case / 2, hh: 0, hi: -1, bc: true, ..Default::default() };
            let f = V3::new(0.1, -0.07, 0.35);
            let x = w.fr[1].x;
            for cam in 0..4 {
                // (cam 2, 3: cameras 0, 1 with a direction weight, PHW2: the residual w M (project - z))
                let wm = if cam >= 2 { Some(crate::points::Wm2::new(0.9, 0.35, -0.2, 0.15)) } else { None };
                let cam = cam % 2;
                let o = Ob { id: 0, cam, z: V2::new(3.0, -2.0), w: 1.3, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf: crate::timing::NORS, fid: -1, wm };
                let mut jac = ObsJac::zeros();
                let xh = w.hist.rigs[0].fr.x;
                let r0 = w.obs_res(&x, &o, &p, &f, false, JF | JX | JC | JH, Some(&mut jac)).expect("in front");
                assert!((r0 - w.obs_res_at(&x, &o, &p, &f, Some(&xh), &w.tc, 0, None).unwrap()).norm() < crate::tol(1e-12));
                let h = crate::prec!(1e-6, 4e-3);
                let tol = crate::tol(2e-7);
                let chk = |name: &str, c: usize, an: V2, rp: Option<V2>, rm: Option<V2>| {
                    let nu = (rp.unwrap() - rm.unwrap()) / (2.0 * h);
                    assert!((an - nu).norm() < tol * (1.0 + nu.norm()), "case {} cam {} {} column {}: analytic {} numeric {}", case, cam, name, c, an, nu);
                };
                for c in 0..3 {
                    let mut e = V3::zeros();
                    e[c] = h;
                    chk("point", c, jac.jf.column(c).into_owned(), w.obs_res_at(&x, &o, &p, &(f + e), Some(&xh), &w.tc, 0, None), w.obs_res_at(&x, &o, &p, &(f - e), Some(&xh), &w.tc, 0, None));
                }
                for c in 0..6 {
                    let mut e = [0.0 as Real; 15];
                    e[c] = h;
                    let (xp, hp) = (boxplus(&x, &e), boxplus(&xh, &e));
                    e[c] = -h;
                    let (xm, hm) = (boxplus(&x, &e), boxplus(&xh, &e));
                    chk("observer", c, jac.jx.column(c).into_owned(), w.obs_res_at(&xp, &o, &p, &f, Some(&xh), &w.tc, 0, None), w.obs_res_at(&xm, &o, &p, &f, Some(&xh), &w.tc, 0, None));
                    chk("keyrig", c, jac.jh.column(c).into_owned(), w.obs_res_at(&x, &o, &p, &f, Some(&hp), &w.tc, 0, None), w.obs_res_at(&x, &o, &p, &f, Some(&hm), &w.tc, 0, None));
                }
                // the rotation of the observing camera (a right perturbation of rc)
                let rc0 = w.rc[cam];
                for c in 0..3 {
                    let mut e = V3::zeros();
                    e[c] = h;
                    w.rc[cam] = rc0 * exp_r(&e);
                    let rp = w.obs_res_at(&x, &o, &p, &f, Some(&xh), &w.tc, 0, None);
                    w.rc[cam] = rc0 * exp_r(&(-e));
                    let rm = w.obs_res_at(&x, &o, &p, &f, Some(&xh), &w.tc, 0, None);
                    w.rc[cam] = rc0;
                    chk("camera rotation", c, jac.jc.column(c).into_owned(), rp, rm);
                }
            }
        }
    }
    /// A point made in a keyrig from its pixels (`hist_anchor_px`): from noise-free stereo pixels it lands
    /// on the true point; its rows hold the information of the pixels on the point (R11'R11 = Jp'Jp) and their
    /// coupling to the extrinsics (R11'R12 = Jp'Jc, the columns of the camera rotations and positions), the columns
    /// of the extrinsics against central differences; one camera: the bearing from the pixel, the inverse distance
    /// at its prior with the prior's information
    #[test]
    fn anchor_px_rows() {
        let mut s = 9u64;
        for case in 0..4 {
            let mut w = window(&mut s, case % 2 == 0);
            let slot = 0usize;
            let x = w.hist.rigs[slot].fr.x;
            let hcam = case / 2;
            let pw = x.p + x.r * (w.tc[hcam] + w.rc[hcam] * V3::new(0.4, -0.3, 3.0));
            let stereo = case % 2 == 0;
            let cams: Vec<usize> = if stereo { vec![hcam, 1 - hcam] } else { vec![hcam] };
            let mut obs = Vec::new();
            for &cam in &cams {
                let q = w.rc[cam].transpose() * (x.r.transpose() * (pw - x.p) - w.tc[cam]);
                obs.push(Ob { id: 0, cam, z: w.cam.project(&q, None), w: 1.0 / 3.0, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf: crate::timing::NORS, fid: 3, wm: None });
            }
            let dl = w.dense_delta();
            let rho_true = 1.0 / (pw - (x.p + x.r * w.tc[hcam])).norm();
            let rho0 = if stereo { 0.5 * rho_true } else { rho_true };
            let p = w.hist_anchor_px(slot, &obs, rho0, 0.5, stereo, &dl).expect("anchored");
            assert!(p.bc && p.anch && p.hh == 0 && p.hi == -1 && p.a.nrows() == 3 && p.a.ncols() == 3 + w.k);
            let pos = p.ca + x.r * p.ra * V3::new(p.f[0], p.f[1], 1.0) / p.f[2];
            if stereo {
                assert!((pos - pw).norm() < crate::tol(1e-6) * pw.norm().max(1.0), "case {}: point {} true {}", case, pos, pw);
            } else {
                // the bearing exact, the inverse distance at its prior
                let ca = x.p + x.r * w.tc[hcam];
                assert!(((pos - ca).normalize() - (pw - ca).normalize()).norm() < crate::tol(1e-8), "case {}: bearing", case);
                assert!((p.f[2] - rho0).abs() < crate::tol(1e-12));
            }
            // Jacobians of the pixels: point (3) and extrinsics (12: r0 t0 r1 t1 at columns 0, 3, 6, 9)
            let nc = 3 + w.n_cal;
            let mut jj = M::zeros(nc, nc);
            for o in &obs {
                let mut jac = ObsJac::zeros();
                w.obs_res_at(&x, o, &p, &p.f, Some(&x), &w.tc, JF | JX | JC | JH, Some(&mut jac)).unwrap();
                let mut jrow = M::zeros(2, nc);
                for r in 0..2 {
                    for c in 0..3 {
                        jrow[(r, c)] = jac.jf[(r, c)];
                    }
                }
                if !stereo {
                    jrow[(0, 2)] = 0.0;
                    jrow[(1, 2)] = 0.0;
                }
                let jx3: M23 = jac.jx.fixed_view::<2, 3>(0, 0).into_owned();
                let jh3: M23 = jac.jh.fixed_view::<2, 3>(0, 0).into_owned();
                let (cr, ct, ch) = (3 + w.cal_col[o.cam] as usize, 3 + w.cal_t[o.cam] as usize, 3 + w.cal_t[hcam] as usize);
                let (ax, ah) = (jx3 * x.r, jh3 * x.r);
                for r in 0..2 {
                    for c in 0..3 {
                        jrow[(r, cr + c)] += jac.jc[(r, c)];
                        jrow[(r, ct + c)] += ax[(r, c)];
                        jrow[(r, ch + c)] += ah[(r, c)];
                    }
                }
                // the extrinsics columns against central differences
                let h = crate::prec!(1e-6, 4e-3);
                for c in 0..3 {
                    let mut e = V3::zeros();
                    e[c] = h;
                    let rc0 = w.rc[o.cam];
                    w.rc[o.cam] = rc0 * exp_r(&e);
                    let rp = w.obs_res_at(&x, o, &p, &p.f, Some(&x), &w.tc, 0, None).unwrap();
                    w.rc[o.cam] = rc0 * exp_r(&(-e));
                    let rm = w.obs_res_at(&x, o, &p, &p.f, Some(&x), &w.tc, 0, None).unwrap();
                    w.rc[o.cam] = rc0;
                    let nu = (rp - rm) / (2.0 * h);
                    let an = V2::new(jac.jc[(0, c)], jac.jc[(1, c)]);
                    assert!((an - nu).norm() < crate::tol(2e-7) * (1.0 + nu.norm()), "case {} cam {} rotation {}: {} {}", case, o.cam, c, an, nu);
                    for cc in 0..2 {
                        let t0 = w.tc[cc];
                        let mut tp = w.tc;
                        tp[cc] = t0 + e;
                        let rp = w.obs_res_at(&x, o, &p, &p.f, Some(&x), &tp, 0, None).unwrap();
                        tp[cc] = t0 - e;
                        let rm = w.obs_res_at(&x, o, &p, &p.f, Some(&x), &tp, 0, None).unwrap();
                        let nu = (rp - rm) / (2.0 * h);
                        let col = 3 + w.cal_t[cc] as usize + c;
                        let an = V2::new(jrow[(0, col)], jrow[(1, col)]);
                        assert!((an - nu).norm() < crate::tol(2e-7) * (1.0 + nu.norm()), "case {} cam {} position of camera {} {}: {} {}", case, o.cam, cc, c, an, nu);
                    }
                }
                jj += jrow.transpose() * &jrow;
            }
            if !stereo {
                jj[(2, 2)] += (1.0 / (0.5 * rho0)).powi(2);
            }
            let r11 = M3::from_fn(|i, j| p.a[(i, j)]);
            let r12 = M::from_fn(3, w.n_cal, |i, j| p.a[(i, 3 + j)]);
            let a11 = M3::from_fn(|i, j| jj[(i, j)]);
            let a12 = M::from_fn(3, w.n_cal, |i, j| jj[(i, 3 + j)]);
            assert!((r11.transpose() * r11 - a11).norm() < crate::tol(1e-8) * (1.0 + a11.norm()), "case {}: information on the point", case);
            let lhs = r11.transpose() * &r12;
            assert!((lhs.clone() - &a12).norm() < crate::tol(1e-8) * (1.0 + a12.norm()), "case {}: coupling to the extrinsics {} {}", case, lhs, a12);
            // nothing on the poses or the other columns
            assert!(p.a.columns(3 + w.n_cal, w.k - w.n_cal).norm() == 0.0);
            // rows zero at the anchored value
            let e0 = p.a.columns(0, 3) * w.pdev(&p, &p.f) + p.a.columns(3, w.k) * &dl - &p.d;
            assert!(e0.norm() < crate::tol(1e-9));
        }
    }
    /// An anchored point: its rows vanish at the anchored value, and predict the change of the residuals of the
    /// keyframe's own observations under a change of the point and of the camera calibration (to first order, in the
    /// three directions the rows keep).
    #[test]
    fn anchor_rows() {
        let mut s = 5u64;
        for case in 0..2 {
            let mut w = window(&mut s, true);
            // the keyframe: frame 0 of the window; a point in front of camera 0, seen by both cameras (case 0) or one
            let ki = 0usize;
            w.fr[ki].kf = true;
            let x = w.fr[ki].x;
            let pw = x.p + x.r * (w.tc[0] + w.rc[0] * V3::new(0.3, -0.2, 4.0));
            let mut obs = Vec::new();
            for cam in 0..(2 - case) {
                let q = w.rc[cam].transpose() * (x.r.transpose() * (pw - x.p) - w.tc[cam]);
                let z = w.cam.project(&q, None) + V2::new(0.3 * rnd(&mut s), 0.3 * rnd(&mut s));
                obs.push(Ob { id: 7, cam, z, w: 1.0, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf: crate::timing::NORS, fid: -1, wm: None });
            }
            // the point as the estimator holds it: world chart about its direction, hosted in the keyframe
            let c0 = x.p + x.r * w.tc[0];
            let dir = pw - c0;
            let mut p = Pt { ra: Win::chart_for(&dir), hcam: 0, hi: ki as i32, host: w.fr[ki].id, ..Default::default() };
            p.f = V3::new(0.01, -0.02, 1.05 / dir.norm());
            p.lin = p.f;
            p.a = M::zeros(3, 3 + w.k);
            for i in 0..3 {
                p.a[(i, i)] = 50.0;
            }
            p.d = V::zeros(3);
            let dl = w.dense_delta();
            let mut st = HistStats::default();
            assert!(w.hist_anchor_k(&mut p, ki, &obs, &dl, &mut st), "case {}: not anchored", case);
            assert!(p.bc && p.anch && p.a.nrows() == 3);
            // residual of the rows at the anchored value: zero
            let e0 = p.a.columns(0, 3) * w.pdev(&p, &p.f) + p.a.columns(3, w.k) * &dl - &p.d;
            assert!(e0.norm() < crate::tol(1e-9), "rows at the anchored value: {}", e0.norm());
            // the normal equations of the observations at the anchored value: J'r = 0 on the point (two cameras)
            if case == 0 {
                let mut g = V3::zeros();
                for o in &obs {
                    let mut jac = ObsJac::zeros();
                    let r = w.obs_res(&x, o, &p, &p.f, false, JF, Some(&mut jac)).unwrap();
                    g += jac.jf.transpose() * r;
                }
                assert!(g.norm() < crate::tol(1e-6), "gradient at the anchored value: {}", g.norm());
                // R'R on the point equals J'J of the observations (the rows hold their information on the point)
                let mut hh = M3::zeros();
                for o in &obs {
                    let mut jac = ObsJac::zeros();
                    w.obs_res(&x, o, &p, &p.f, false, JF, Some(&mut jac)).unwrap();
                    hh += jac.jf.transpose() * jac.jf;
                }
                let rr = M3::from_fn(|i, j| p.a[(i, j)]);
                // (the third column of the rows is on the deviation as `pdev` has it: one at the linearization point)
                assert!((rr.transpose() * rr - hh).norm() < crate::tol(1e-8) * (1.0 + hh.norm()), "information on the point");
            }
        }
    }
}
