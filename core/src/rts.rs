//! Backward smoothing, forward side (`RTS=<file>`; design: report/consider_rts_design.md of the estimator directory,
//! sections 3 and 4). The backward pass is `smooth.rs` (`srif smooth`).
//!
//! At the end of every solve the normal equations `(H, g)` at the final estimates (points eliminated) are kept with a
//! map of their columns (`rts_capture`). When a frame stops being a variable of its own in the slide that follows
//! (it is eliminated, becomes latents, or is adopted as a keyrig), and when a keyrig is eliminated, its linearized
//! conditional given the variables that remain is taken from that system and written as a record: with E the
//! columns that leave, M the columns marginalized (latents, the considered calibration columns of `CONS`, the
//! columns of variables already recorded from this capture, columns of no known variable) and R all the others,
//! `e0 = -Hs_ee^-1 gs_e`, `S = -Hs_ee^-1 Hs_er` with `(Hs, gs)` the Schur complement of `(H + 1e-9 I, g)` over M
//! (`conditional`, in double whatever `Real` is). The filter's own elimination (elim.rs, latents.rs) is not used:
//! its approximations do not enter the records. Nothing here changes what the estimator computes.
//!
//! Tangent coordinates (all as `nav::boxplus` / `nav::boxminus`, 15 components p, theta (right), v, ba, bg): a frame
//! is a `Nav` with its 15 columns; a keyrig is a `Nav` of which components 0..6 are columns (`Hist::step` applies
//! the same position and right-attitude increments); a calibration column is its entry of `Win::dense_delta`.
//!
//! Calibration records (design section 8): with the calibration columns as a variable per epoch, tied to the next
//! epoch by the walk. In `cal_walk` (and in `cal_inflate`, the release of the safe start), right before the old copy
//! c of the calibration is eliminated, the stack `[c | c' | rest | rhs]` holds everything the filter will ever know
//! of c beyond c' and the rest; its conditional (E: the old copy's columns that are not considered; M: latents, the
//! considered columns of both copies, columns of no known variable; R: the new copy's columns that are not
//! considered, the keyrigs, the block frames) is written as a calibration record (`rts_cal`). Frame, adoption and
//! keyrig records carry the epoch of their capture (the newest frame's identifier), so that the backward pass knows
//! which calibration they were conditioned on.
//!
//! The record file (little-endian; every f64 a double whatever `Real` is):
//!   header    8 bytes "SRIFRTS\0", u32 version (2), u32 0
//!   record    4 bytes "RREC", u32 kind, u64 L, L bytes of payload, u64 L again. The last 8 bytes of the file give
//!             the length of the last record, and so on backwards; `read_rev` makes an index by a forward pass over
//!             the headers instead (it then also reads a file whose last record was cut off) and reads it backwards.
//!   kinds     0: a frame leaves entirely (15 components); 1: a frame becomes a keyrig (its velocity and biases,
//!             components 6..15, leave; its pose stays as the keyrig of the same identifier); 2: a keyrig is
//!             eliminated (components 0..6); 3: the final record; 4: a calibration step; 5: the names of the
//!             calibration columns (written once, at the start); 6: the map of the segment's world into the frame of
//!             the trajectory (runs of several segments only, below).
//!   Nav       p, v, ba, bg (3 f64 each), r (9 f64, column-major): 21 f64
//!   R list    u32 nv, nv x [u32 kind (0 frame, 1 keyrig, 2 calibration), i32 id (-1: calibration), u32 nc, nc x u32
//!             components (calibration: its column indices), value (frame, keyrig: Nav at the capture; calibration:
//!             nc x f64 entries of `dense_delta` at the capture)]
//!   kinds 0-2 i32 id, i32 epoch (the newest frame at the capture), f64 t, u32 valid, u32 ne, ne x u32 components, Nav
//!             state (the linearization point of the record: the value at the capture; the value at leaving when the
//!             record is not valid), and when valid: ne x f64 e0, R list, then S: ne x (sum of nc) f64, row by row,
//!             its columns in the order of the components listed.
//!   kind 3    u32 nf, nf x [i32 id, f64 t, Nav] (the frames of the window), u32 nk, nk x [i32 id, f64 t, Nav] (the
//!             keyrigs), u32 nc, nc x f64 (`dense_delta` of the calibration columns), all at the end of the run.
//!   kind 4    i32 prev (the newest frame when the step is made: the old copy is the calibration of its solve and of
//!             the epochs before it back to the previous step), f64 t (its time), u32 sub (0 the walk, 1 the release
//!             of the safe start, `cal_inflate`), u32 valid, u32 ne, ne x u32 calibration columns (E), ne x f64 their
//!             entries of `dense_delta`, ne x u32 flags (1: artificial phase, the column is under the safe start's
//!             hold or opening), and when valid: ne x f64 e0, R list, S (ne x sum of nc), then u32 n2: 0, or the
//!             conditional of the columns without the flag given R and the flagged columns (mixed flags only): n2 x
//!             u32 columns, n2 x f64 e0, S2 (n2 x (sum of nc + number of flagged columns); the flagged columns
//!             behind R's, in the order of E).
//!   kind 5    u32 n, n x [u32 length, bytes] (UTF-8)
//!   kind 6    u32 seg (the segment's index in `<trajectory>.seg`), u32 identity (1: the segment keeps its own
//!             world), f64 yaw (rad), 3 f64 translation: `restart::Yaw` exactly as the run applied it (its `Real`
//!             values; the segment file prints them rounded)
//!
//! Runs of several segments (restart.rs: a restart after a divergence or a loss of tracking keeps the segment up to
//! its last healthy frame h): when such a restart ends segment k, its records so far get a kind 6 record and are kept
//! as `<file>.seg<k>` (no final record; they go on past h up to the frame of the declaration); the next segment writes
//! `<file>` anew. The last segment's file gets its kind 6 record right before the final record. A restart that
//! discards a start (grace time, VIASN, a tracking-lost start not held) makes `<file>` again as before. Files
//! `<file>.seg<k>` of an earlier run are removed at the run's first setup. A run of one segment writes no kind 6
//! record and no `.seg<k>` file.
//! Size: a frame record is about 8 x (15 x number of R columns + 21 x R variables) bytes; with 200 columns in the
//! solve about 25 kB per frame. A calibration record: 8 x n_cal x (n_cal + columns of the keyrigs and block frames).
use crate::Real;
use crate::brk::Brk;
use crate::mat::{M, M3, V, V3};
use crate::nav::Nav;
use crate::prof::Tic;
use nalgebra::{DMatrix, DVector, Matrix3, Vector3};
use std::collections::BTreeMap;
use std::io::{Read, Seek, SeekFrom, Write};

pub const MAGIC: &[u8; 8] = b"SRIFRTS\0";
pub const VERSION: u32 = 2;
pub const REC: &[u8; 4] = b"RREC";
/// the length of the file header
pub const HDR: u64 = 16;
pub const KIND_LEAVE: u32 = 0;
pub const KIND_ADOPT: u32 = 1;
pub const KIND_KEYRIG: u32 = 2;
pub const KIND_FINAL: u32 = 3;
pub const KIND_CAL: u32 = 4;
pub const KIND_NAMES: u32 = 5;
pub const KIND_XF: u32 = 6;
/// the steps of a calibration record: the walk (`cal_walk`), the release of the safe start (`cal_inflate`)
pub const SUB_WALK: u32 = 0;
pub const SUB_RELEASE: u32 = 1;
/// the kinds of the variables of R in a record
pub const VK_FRAME: u32 = 0;
pub const VK_KEYRIG: u32 = 1;
pub const VK_CAL: u32 = 2;
/// the regularization of the conditional (design 3.2: the Schur complement of H + 1e-9 I)
pub const EPS: f64 = 1e-9;

// ---- the state in double

/// A navigation state in double (the records hold these whatever `Real` is).
#[derive(Clone, Copy, Debug)]
pub struct Nav64 {
    pub p: Vector3<f64>,
    pub v: Vector3<f64>,
    pub ba: Vector3<f64>,
    pub bg: Vector3<f64>,
    pub r: Matrix3<f64>,
}
impl Default for Nav64 {
    fn default() -> Self {
        Nav64 { p: Vector3::zeros(), v: Vector3::zeros(), ba: Vector3::zeros(), bg: Vector3::zeros(), r: Matrix3::identity() }
    }
}
fn skew64(v: &Vector3<f64>) -> Matrix3<f64> {
    Matrix3::new(0.0, -v.z, v.y, v.z, 0.0, -v.x, -v.y, v.x, 0.0)
}
/// the rotation of a rotation vector (Rodrigues)
pub fn exp64(w: &Vector3<f64>) -> Matrix3<f64> {
    let a = w.norm();
    if a < 1e-14 {
        return Matrix3::identity();
    }
    let s = skew64(&(w / a));
    Matrix3::identity() + a.sin() * s + (1.0 - a.cos()) * (s * s)
}
/// the rotation vector of a rotation matrix, as `nav::log_r`: the quaternion by Shoemake's method, the angle by
/// atan2 (accurate for small angles, where acos of the trace is not)
pub fn log64(m: &Matrix3<f64>) -> Vector3<f64> {
    let mut q = [0.0f64; 4]; // x y z w
    let mut t = m[(0, 0)] + m[(1, 1)] + m[(2, 2)];
    if t > 0.0 {
        t = (t + 1.0).sqrt();
        q[3] = 0.5 * t;
        t = 0.5 / t;
        q[0] = (m[(2, 1)] - m[(1, 2)]) * t;
        q[1] = (m[(0, 2)] - m[(2, 0)]) * t;
        q[2] = (m[(1, 0)] - m[(0, 1)]) * t;
    } else {
        let mut i = 0;
        if m[(1, 1)] > m[(0, 0)] {
            i = 1;
        }
        if m[(2, 2)] > m[(i, i)] {
            i = 2;
        }
        let j = (i + 1) % 3;
        let k = (j + 1) % 3;
        t = (m[(i, i)] - m[(j, j)] - m[(k, k)] + 1.0).sqrt();
        q[i] = 0.5 * t;
        t = 0.5 / t;
        q[3] = (m[(k, j)] - m[(j, k)]) * t;
        q[j] = (m[(j, i)] + m[(i, j)]) * t;
        q[k] = (m[(k, i)] + m[(i, k)]) * t;
    }
    let vec = Vector3::new(q[0], q[1], q[2]);
    let mut n = vec.norm();
    if n == 0.0 {
        return Vector3::zeros();
    }
    let angle = 2.0 * n.atan2(q[3].abs());
    if q[3] < 0.0 {
        n = -n;
    }
    vec * (angle / n)
}
impl Nav64 {
    pub fn of(x: &Nav) -> Nav64 {
        Nav64 {
            p: x.p.map(|a| f64::from(a)),
            v: x.v.map(|a| f64::from(a)),
            ba: x.ba.map(|a| f64::from(a)),
            bg: x.bg.map(|a| f64::from(a)),
            r: x.r.map(|a| f64::from(a)),
        }
    }
    pub fn to_nav(&self) -> Nav {
        Nav { p: self.p.map(|a| a as Real), v: self.v.map(|a| a as Real), ba: self.ba.map(|a| a as Real), bg: self.bg.map(|a| a as Real), r: self.r.map(|a| a as Real) }
    }
    /// self [+] d, as `nav::boxplus`
    pub fn plus(&self, d: &[f64; 15]) -> Nav64 {
        let mut y = *self;
        y.p += Vector3::new(d[0], d[1], d[2]);
        y.r = self.r * exp64(&Vector3::new(d[3], d[4], d[5]));
        y.v += Vector3::new(d[6], d[7], d[8]);
        y.ba += Vector3::new(d[9], d[10], d[11]);
        y.bg += Vector3::new(d[12], d[13], d[14]);
        y
    }
    /// self [-] b, as `nav::boxminus` (b.plus(&self.minus(b)) is self)
    pub fn minus(&self, b: &Nav64) -> [f64; 15] {
        let (dp, th, dv, da, dg) = (self.p - b.p, log64(&(b.r.transpose() * self.r)), self.v - b.v, self.ba - b.ba, self.bg - b.bg);
        let mut d = [0.0f64; 15];
        for i in 0..3 {
            d[i] = dp[i];
            d[3 + i] = th[i];
            d[6 + i] = dv[i];
            d[9 + i] = da[i];
            d[12 + i] = dg[i];
        }
        d
    }
}

// ---- the conditional (a pure function)

/// (`conditional`) the size of the right-hand side (entries) from which its columns are solved in parallel parts
const COND_PAR_MIN: usize = 8192;

/// The conditional of the columns `e` given the columns `r`, the columns `m` marginalized, of the quadratic with
/// Hessian `h` and gradient `g` (cost 0.5 x' H x + g' x in the deviations x from the present values): the E part of
/// the minimum over E and M with R held is `e0 + S dr`. Returns `(e0, S)` (S: |e| x |r|, its columns in the order of
/// `r`). Computed as one solve of `(H + EPS I)` restricted to E and M for the right-hand sides `-[g | H_.,r]`, which
/// is the Schur complement of `(H + EPS I, g)` over M restricted to E and R. Columns in none of the three sets are
/// held at their present values. None when that block is not positive definite or the solution is not finite.
pub fn conditional(h: &DMatrix<f64>, g: &DVector<f64>, e: &[usize], r: &[usize], m: &[usize]) -> Option<(DVector<f64>, DMatrix<f64>)> {
    let (ne, nr) = (e.len(), r.len());
    let q: Vec<usize> = e.iter().chain(m.iter()).copied().collect();
    let nq = q.len();
    if ne == 0 {
        return None;
    }
    let mut a = DMatrix::<f64>::zeros(nq, nq);
    for (i, &qi) in q.iter().enumerate() {
        for (j, &qj) in q.iter().enumerate() {
            a[(i, j)] = h[(qi, qj)];
        }
        a[(i, i)] += EPS;
    }
    let mut b = DMatrix::<f64>::zeros(nq, nr + 1);
    for (i, &qi) in q.iter().enumerate() {
        b[(i, 0)] = -g[qi];
        for (j, &rj) in r.iter().enumerate() {
            b[(i, j + 1)] = -h[(qi, rj)];
        }
    }
    let ch = a.cholesky()?;
    // (the solve takes the columns of the right-hand side one by one, each by itself: with many of them, in parallel
    //  parts of a few columns; the same numbers)
    let mut x = b;
    if nq * (nr + 1) >= COND_PAR_MIN {
        use rayon::prelude::*;
        x.as_mut_slice().par_chunks_mut(nq * 8).for_each(|part| {
            let mut v = nalgebra::DMatrixViewMut::from_slice(part, nq, part.len() / nq);
            ch.solve_mut(&mut v);
        });
    } else {
        ch.solve_mut(&mut x);
    }
    if !x.iter().all(|v| v.is_finite()) {
        return None;
    }
    let e0 = DVector::from_iterator(ne, (0..ne).map(|i| x[(i, 0)]));
    let s = DMatrix::from_fn(ne, nr, |i, j| x[(i, j + 1)]);
    Some((e0, s))
}

/// `a.tr_mul(a)` (A'A as nalgebra forms it: every entry the dot product of two columns, with eight running sums
/// over the rows taken eight at a time, the sums added in a fixed order, then the rows left over one by one), bit
/// for bit, at the cost of the entries that are not zero. The stack of a calibration step is a triangular block over
/// a few rows: most of a column is zero. For each column the blocks of eight rows that hold a nonzero entry are
/// listed; the product of two columns runs over the blocks both hold (a block one of them does not hold adds
/// products with zero to the running sums, which leaves them as they are). The two orders of a product of columns
/// are the same sums of the same terms: the upper triangle is computed (its columns in parallel) and mirrored.
pub fn gram_cols(a: &DMatrix<f64>) -> DMatrix<f64> {
    use rayon::prelude::*;
    let (m, n) = a.shape();
    let nb = m / 8;
    let ad = a.as_slice();
    // per column: its blocks (offsets into `bl`), and whether they are consecutive
    let mut bo: Vec<usize> = Vec::with_capacity(n + 1);
    let mut bl: Vec<u32> = Vec::new();
    let mut run: Vec<bool> = Vec::with_capacity(n);
    bo.push(0);
    for j in 0..n {
        let c = &ad[j * m..(j + 1) * m];
        let b0 = bl.len();
        for b in 0..nb {
            if c[8 * b..8 * b + 8].iter().any(|x| *x != 0.0) {
                bl.push(b as u32);
            }
        }
        run.push(bl.len() == b0 || (bl[bl.len() - 1] - bl[b0]) as usize + 1 == bl.len() - b0);
        bo.push(bl.len());
    }
    let (bo, bl, run) = (&bo, &bl, &run);
    #[inline(always)]
    fn block(acc: &mut [f64; 8], x: &[f64], y: &[f64]) {
        let (x, y) = (&x[..8], &y[..8]);
        for t in 0..8 {
            acc[t] += x[t] * y[t];
        }
    }
    let mut h = DMatrix::<f64>::zeros(n, n);
    if n == 0 {
        return h;
    }
    h.as_mut_slice().par_chunks_mut(n).enumerate().for_each(|(j, hj)| {
        let cj = &ad[j * m..(j + 1) * m];
        let lj = &bl[bo[j]..bo[j + 1]];
        for i in 0..=j {
            let ci = &ad[i * m..(i + 1) * m];
            let li = &bl[bo[i]..bo[i + 1]];
            let mut acc = [0.0f64; 8];
            if run[i] && run[j] {
                if !li.is_empty() && !lj.is_empty() {
                    let lo = li[0].max(lj[0]) as usize;
                    let hi = (li[li.len() - 1].min(lj[lj.len() - 1]) as usize) + 1;
                    let mut b = lo;
                    while b < hi {
                        block(&mut acc, &ci[8 * b..], &cj[8 * b..]);
                        b += 1;
                    }
                }
            } else {
                let (mut p, mut q) = (0, 0);
                while p < li.len() && q < lj.len() {
                    let (x, y) = (li[p], lj[q]);
                    if x == y {
                        block(&mut acc, &ci[8 * x as usize..], &cj[8 * x as usize..]);
                        p += 1;
                        q += 1;
                    } else if x < y {
                        p += 1;
                    } else {
                        q += 1;
                    }
                }
            }
            let mut res = 0.0f64;
            res += acc[0] + acc[4];
            res += acc[1] + acc[5];
            res += acc[2] + acc[6];
            res += acc[3] + acc[7];
            for t in 8 * nb..m {
                res += ci[t] * cj[t];
            }
            hj[i] = res;
        }
    });
    let hd = h.as_mut_slice();
    for j in 0..n {
        for i in 0..j {
            hd[i * n + j] = hd[j * n + i];
        }
    }
    h
}

// ---- records

/// a variable of R in a record: kind (`VK_*`), identifier, components (calibration: its column indices), value
#[derive(Clone, Debug, Default)]
pub struct RVar {
    pub kind: u32,
    pub id: i32,
    pub comps: Vec<u32>,
    /// (frame, keyrig) its state at the capture
    pub nav: Nav64,
    /// (calibration) the entries of `dense_delta` at the capture, one per component
    pub vals: Vec<f64>,
}
/// the record of a frame or keyrig that leaves (kinds 0, 1, 2)
#[derive(Clone, Debug, Default)]
pub struct Record {
    pub kind: u32,
    pub id: i32,
    /// the newest frame at the capture the record was made from (the calibration it is conditioned on is that of
    /// this epoch)
    pub epoch: i32,
    pub t: f64,
    pub valid: bool,
    pub ecomps: Vec<u32>,
    pub state: Nav64,
    pub e0: Vec<f64>,
    pub rvars: Vec<RVar>,
    /// ne x (number of columns of R), row by row
    pub s: Vec<f64>,
}
/// the final record: the frames and keyrigs at the end of the run, the calibration entries of `dense_delta`
#[derive(Clone, Debug, Default)]
pub struct Final {
    pub frames: Vec<(i32, f64, Nav64)>,
    pub keyrigs: Vec<(i32, f64, Nav64)>,
    pub cal: Vec<f64>,
}
/// the record of a calibration step (kind 4): the old copy of the calibration given the new copy, the keyrigs and
/// the block frames
#[derive(Clone, Debug, Default)]
pub struct CalRecord {
    /// the newest frame at the step (its solve, and the epochs back to the previous step, have the old copy)
    pub prev: i32,
    pub t: f64,
    /// `SUB_WALK` or `SUB_RELEASE`
    pub sub: u32,
    pub valid: bool,
    /// E: calibration columns, their entries of `dense_delta` at the step, the flag of the artificial phase
    pub cols: Vec<u32>,
    pub vals: Vec<f64>,
    pub flags: Vec<bool>,
    pub e0: Vec<f64>,
    pub rvars: Vec<RVar>,
    /// ne x (number of columns of R), row by row
    pub s: Vec<f64>,
    /// (mixed flags) the columns without the flag given R and the flagged columns of E: columns, e0, S
    /// (|cols2| x (number of columns of R + number of flagged columns))
    pub cols2: Vec<u32>,
    pub e02: Vec<f64>,
    pub s2: Vec<f64>,
}
/// (kind 6) the map of a segment's world into the frame of the trajectory, as the run applied it
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SegXf {
    pub seg: u32,
    pub ident: bool,
    pub psi: f64,
    pub tau: [f64; 3],
}
impl SegXf {
    pub fn of(seg: usize, xf: &crate::restart::Yaw) -> SegXf {
        SegXf { seg: seg as u32, ident: xf.is_identity(), psi: f64::from(xf.psi), tau: [f64::from(xf.tau[0]), f64::from(xf.tau[1]), f64::from(xf.tau[2])] }
    }
    /// the map again, bit for bit (the values were stored from `Real`)
    pub fn yaw(&self) -> crate::restart::Yaw {
        if self.ident {
            crate::restart::Yaw::identity()
        } else {
            crate::restart::Yaw::new(self.psi as Real, V3::new(self.tau[0] as Real, self.tau[1] as Real, self.tau[2] as Real))
        }
    }
    pub fn encode(&self) -> Vec<u8> {
        let mut e = Enc(Vec::with_capacity(40));
        e.u32(self.seg);
        e.u32(self.ident as u32);
        e.f64(self.psi);
        e.f64s(&self.tau);
        e.0
    }
    pub fn decode(b: &[u8]) -> Result<SegXf, String> {
        let mut d = Dec { b, o: 0 };
        Ok(SegXf { seg: d.u32()?, ident: d.u32()? != 0, psi: d.f64()?, tau: [d.f64()?, d.f64()?, d.f64()?] })
    }
}
pub enum Rec {
    Frame(Record),
    Final(Final),
    Cal(CalRecord),
    Names(Vec<String>),
    Xf(SegXf),
}

struct Enc(Vec<u8>);
impl Enc {
    fn u32(&mut self, x: u32) {
        self.0.extend_from_slice(&x.to_le_bytes());
    }
    fn i32(&mut self, x: i32) {
        self.0.extend_from_slice(&x.to_le_bytes());
    }
    fn f64(&mut self, x: f64) {
        self.0.extend_from_slice(&x.to_le_bytes());
    }
    fn v3(&mut self, v: &Vector3<f64>) {
        for i in 0..3 {
            self.f64(v[i]);
        }
    }
    fn nav(&mut self, x: &Nav64) {
        self.v3(&x.p);
        self.v3(&x.v);
        self.v3(&x.ba);
        self.v3(&x.bg);
        for c in 0..3 {
            for r in 0..3 {
                self.f64(x.r[(r, c)]);
            }
        }
    }
}
struct Dec<'a> {
    b: &'a [u8],
    o: usize,
}
impl<'a> Dec<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8], String> {
        let b: &'a [u8] = self.b;
        if self.o + n > b.len() {
            return Err(format!("record shorter than its contents ({} bytes)", b.len()));
        }
        let s = &b[self.o..self.o + n];
        self.o += n;
        Ok(s)
    }
    fn u32(&mut self) -> Result<u32, String> {
        let s = self.take(4)?;
        Ok(u32::from_le_bytes([s[0], s[1], s[2], s[3]]))
    }
    fn i32(&mut self) -> Result<i32, String> {
        let s = self.take(4)?;
        Ok(i32::from_le_bytes([s[0], s[1], s[2], s[3]]))
    }
    fn f64(&mut self) -> Result<f64, String> {
        let s = self.take(8)?;
        let mut a = [0u8; 8];
        a.copy_from_slice(s);
        Ok(f64::from_le_bytes(a))
    }
    /// a count, bounded by what is left of the record (each counted item takes at least `item` bytes)
    fn count(&mut self, item: usize) -> Result<usize, String> {
        let n = self.u32()? as usize;
        if n * item.max(1) > self.b.len() - self.o {
            return Err(format!("count {} beyond the end of the record", n));
        }
        Ok(n)
    }
    fn v3(&mut self) -> Result<Vector3<f64>, String> {
        Ok(Vector3::new(self.f64()?, self.f64()?, self.f64()?))
    }
    fn nav(&mut self) -> Result<Nav64, String> {
        let (p, v, ba, bg) = (self.v3()?, self.v3()?, self.v3()?, self.v3()?);
        let mut r = Matrix3::zeros();
        for c in 0..3 {
            for q in 0..3 {
                r[(q, c)] = self.f64()?;
            }
        }
        Ok(Nav64 { p, v, ba, bg, r })
    }
}
impl Enc {
    fn rvars(&mut self, rvars: &[RVar]) {
        self.u32(rvars.len() as u32);
        for v in rvars {
            self.u32(v.kind);
            self.i32(v.id);
            self.u32(v.comps.len() as u32);
            for &c in &v.comps {
                self.u32(c);
            }
            if v.kind == VK_CAL {
                for &x in &v.vals {
                    self.f64(x);
                }
            } else {
                self.nav(&v.nav);
            }
        }
    }
    fn f64s(&mut self, x: &[f64]) {
        for &a in x {
            self.f64(a);
        }
    }
}
impl<'a> Dec<'a> {
    fn rvars(&mut self, owner: i32) -> Result<Vec<RVar>, String> {
        let nv = self.count(12)?;
        let mut out = Vec::with_capacity(nv);
        for _ in 0..nv {
            let mut v = RVar { kind: self.u32()?, id: self.i32()?, ..Default::default() };
            let nc = self.count(4)?;
            for _ in 0..nc {
                v.comps.push(self.u32()?);
            }
            if v.kind == VK_CAL {
                for _ in 0..nc {
                    v.vals.push(self.f64()?);
                }
            } else {
                if v.comps.iter().any(|&c| c >= 15) {
                    return Err(format!("a component of variable {} in the record of {}", v.id, owner));
                }
                v.nav = self.nav()?;
            }
            out.push(v);
        }
        Ok(out)
    }
    fn f64s(&mut self, n: usize) -> Result<Vec<f64>, String> {
        if n * 8 > self.b.len() - self.o {
            return Err(format!("{} numbers beyond the end of the record", n));
        }
        (0..n).map(|_| self.f64()).collect()
    }
}
/// the number of columns of R
pub fn nrc_of(rvars: &[RVar]) -> usize {
    rvars.iter().map(|v| v.comps.len()).sum()
}
impl Record {
    /// the number of columns of S
    pub fn nrc(&self) -> usize {
        nrc_of(&self.rvars)
    }
    pub fn encode(&self) -> Vec<u8> {
        let mut e = Enc(Vec::with_capacity(64 + 8 * (self.s.len() + 22 * self.rvars.len())));
        e.i32(self.id);
        e.i32(self.epoch);
        e.f64(self.t);
        e.u32(self.valid as u32);
        e.u32(self.ecomps.len() as u32);
        for &c in &self.ecomps {
            e.u32(c);
        }
        e.nav(&self.state);
        if self.valid {
            e.f64s(&self.e0);
            e.rvars(&self.rvars);
            e.f64s(&self.s);
        }
        e.0
    }
    pub fn decode(kind: u32, b: &[u8]) -> Result<Record, String> {
        let mut d = Dec { b, o: 0 };
        let mut r = Record { kind, ..Default::default() };
        r.id = d.i32()?;
        r.epoch = d.i32()?;
        r.t = d.f64()?;
        r.valid = d.u32()? != 0;
        let ne = d.count(4)?;
        for _ in 0..ne {
            let c = d.u32()?;
            if c >= 15 {
                return Err(format!("component {} of the record of {}", c, r.id));
            }
            r.ecomps.push(c);
        }
        r.state = d.nav()?;
        if r.valid {
            r.e0 = d.f64s(ne)?;
            r.rvars = d.rvars(r.id)?;
            r.s = d.f64s(ne * r.nrc())?;
        }
        Ok(r)
    }
}
impl CalRecord {
    pub fn nrc(&self) -> usize {
        nrc_of(&self.rvars)
    }
    pub fn n_flagged(&self) -> usize {
        self.flags.iter().filter(|&&f| f).count()
    }
    pub fn encode(&self) -> Vec<u8> {
        let mut e = Enc(Vec::with_capacity(64 + 8 * (self.s.len() + self.s2.len() + 22 * self.rvars.len())));
        e.i32(self.prev);
        e.f64(self.t);
        e.u32(self.sub);
        e.u32(self.valid as u32);
        e.u32(self.cols.len() as u32);
        for &c in &self.cols {
            e.u32(c);
        }
        e.f64s(&self.vals);
        for &f in &self.flags {
            e.u32(f as u32);
        }
        if self.valid {
            e.f64s(&self.e0);
            e.rvars(&self.rvars);
            e.f64s(&self.s);
            e.u32(self.cols2.len() as u32);
            for &c in &self.cols2 {
                e.u32(c);
            }
            e.f64s(&self.e02);
            e.f64s(&self.s2);
        }
        e.0
    }
    pub fn decode(b: &[u8]) -> Result<CalRecord, String> {
        let mut d = Dec { b, o: 0 };
        let mut r = CalRecord { prev: d.i32()?, t: d.f64()?, sub: d.u32()?, valid: d.u32()? != 0, ..Default::default() };
        let ne = d.count(4)?;
        for _ in 0..ne {
            r.cols.push(d.u32()?);
        }
        r.vals = d.f64s(ne)?;
        for _ in 0..ne {
            r.flags.push(d.u32()? != 0);
        }
        if r.valid {
            r.e0 = d.f64s(ne)?;
            r.rvars = d.rvars(r.prev)?;
            r.s = d.f64s(ne * r.nrc())?;
            let n2 = d.count(4)?;
            for _ in 0..n2 {
                let c = d.u32()?;
                if !r.cols.contains(&c) {
                    return Err(format!("column {} of the second conditional is not in E (calibration record of {})", c, r.prev));
                }
                r.cols2.push(c);
            }
            r.e02 = d.f64s(n2)?;
            r.s2 = d.f64s(n2 * (r.nrc() + r.n_flagged()))?;
        }
        Ok(r)
    }
}
pub fn encode_names(names: &[String]) -> Vec<u8> {
    let mut e = Enc(Vec::new());
    e.u32(names.len() as u32);
    for n in names {
        e.u32(n.len() as u32);
        e.0.extend_from_slice(n.as_bytes());
    }
    e.0
}
pub fn decode_names(b: &[u8]) -> Result<Vec<String>, String> {
    let mut d = Dec { b, o: 0 };
    let n = d.count(4)?;
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        let l = d.count(1)?;
        out.push(String::from_utf8_lossy(d.take(l)?).into_owned());
    }
    Ok(out)
}
impl Final {
    pub fn encode(&self) -> Vec<u8> {
        let mut e = Enc(Vec::new());
        for list in [&self.frames, &self.keyrigs] {
            e.u32(list.len() as u32);
            for (id, t, x) in list.iter() {
                e.i32(*id);
                e.f64(*t);
                e.nav(x);
            }
        }
        e.u32(self.cal.len() as u32);
        for &x in &self.cal {
            e.f64(x);
        }
        e.0
    }
    pub fn decode(b: &[u8]) -> Result<Final, String> {
        let mut d = Dec { b, o: 0 };
        let mut f = Final::default();
        for k in 0..2 {
            let n = d.count(4 + 8 + 21 * 8)?;
            for _ in 0..n {
                let (id, t, x) = (d.i32()?, d.f64()?, d.nav()?);
                if k == 0 {
                    f.frames.push((id, t, x));
                } else {
                    f.keyrigs.push((id, t, x));
                }
            }
        }
        let nc = d.count(8)?;
        for _ in 0..nc {
            f.cal.push(d.f64()?);
        }
        Ok(f)
    }
}

pub fn write_header<W: Write>(w: &mut W) -> std::io::Result<()> {
    w.write_all(MAGIC)?;
    w.write_all(&VERSION.to_le_bytes())?;
    w.write_all(&0u32.to_le_bytes())
}
pub fn write_rec<W: Write>(w: &mut W, kind: u32, payload: &[u8]) -> std::io::Result<()> {
    let l = payload.len() as u64;
    w.write_all(REC)?;
    w.write_all(&kind.to_le_bytes())?;
    w.write_all(&l.to_le_bytes())?;
    w.write_all(payload)?;
    w.write_all(&l.to_le_bytes())
}
/// the record file of ended segment `seg` of a run whose records are `path`
pub fn seg_file_name(path: &str, seg: usize) -> String {
    format!("{}.seg{}", path, seg)
}
/// removes the files `<path>.seg<k>` (k decimal digits) in the directory of `path`; returns their number
fn remove_seg_files(path: &str) -> usize {
    let p = std::path::Path::new(path);
    let (dir, name) = match p.file_name().and_then(|n| n.to_str()) {
        Some(n) => (p.parent().filter(|d| !d.as_os_str().is_empty()).unwrap_or(std::path::Path::new(".")), n),
        None => return 0,
    };
    let pre = format!("{}.seg", name);
    let mut n = 0;
    if let Ok(rd) = std::fs::read_dir(dir) {
        for ent in rd.flatten() {
            let fname = ent.file_name();
            let Some(f) = fname.to_str() else { continue };
            let Some(k) = f.strip_prefix(&pre) else { continue };
            if !k.is_empty() && k.bytes().all(|c| c.is_ascii_digit()) && ent.file_type().map_or(false, |t| t.is_file()) && std::fs::remove_file(ent.path()).is_ok() {
                n += 1;
            }
        }
    }
    n
}
fn ioe(e: std::io::Error) -> String {
    e.to_string()
}
/// Every record of the file, from the last to the first, to `f`; returns their number. The index is made by a
/// forward pass over the record headers: a file whose last record was cut off (a run that did not end) is read up
/// to it, with a message.
pub fn read_rev<R: Read + Seek, F: FnMut(Rec)>(r: &mut R, mut f: F) -> Result<usize, String> {
    let len = r.seek(SeekFrom::End(0)).map_err(ioe)?;
    if len < HDR {
        return Err("not a record file of RTS (too short)".into());
    }
    r.seek(SeekFrom::Start(0)).map_err(ioe)?;
    let mut h = [0u8; 16];
    r.read_exact(&mut h).map_err(ioe)?;
    if h[0..8] != MAGIC[..] {
        return Err("not a record file of RTS (magic)".into());
    }
    let ver = u32::from_le_bytes([h[8], h[9], h[10], h[11]]);
    if ver != VERSION {
        return Err(format!("record file of version {}, this binary reads version {} only (make the records again)", ver, VERSION));
    }
    let mut idx: Vec<(u64, u32, u64)> = Vec::new();
    let mut pos = HDR;
    let mut cut = false;
    while pos < len {
        if len - pos < 24 {
            cut = true;
            break;
        }
        r.seek(SeekFrom::Start(pos)).map_err(ioe)?;
        let mut rh = [0u8; 16];
        r.read_exact(&mut rh).map_err(ioe)?;
        let kind = u32::from_le_bytes([rh[4], rh[5], rh[6], rh[7]]);
        let mut l8 = [0u8; 8];
        l8.copy_from_slice(&rh[8..16]);
        let l = u64::from_le_bytes(l8);
        if rh[0..4] != REC[..] || l > len - pos - 24 {
            cut = true;
            break;
        }
        r.seek(SeekFrom::Start(pos + 16 + l)).map_err(ioe)?;
        let mut t8 = [0u8; 8];
        r.read_exact(&mut t8).map_err(ioe)?;
        if u64::from_le_bytes(t8) != l {
            cut = true;
            break;
        }
        idx.push((pos, kind, l));
        pos += 24 + l;
    }
    if cut {
        eprintln!("smooth: the record file ends with an incomplete record at byte {} (a run that did not end?): read up to there", pos);
    }
    for &(p, kind, l) in idx.iter().rev() {
        r.seek(SeekFrom::Start(p + 16)).map_err(ioe)?;
        let mut pl = vec![0u8; l as usize];
        r.read_exact(&mut pl).map_err(ioe)?;
        let rec = match kind {
            KIND_FINAL => Rec::Final(Final::decode(&pl)?),
            KIND_LEAVE | KIND_ADOPT | KIND_KEYRIG => Rec::Frame(Record::decode(kind, &pl).map_err(|e| format!("record at byte {}: {}", p, e))?),
            KIND_CAL => Rec::Cal(CalRecord::decode(&pl).map_err(|e| format!("calibration record at byte {}: {}", p, e))?),
            KIND_NAMES => Rec::Names(decode_names(&pl)?),
            KIND_XF => Rec::Xf(SegXf::decode(&pl)?),
            _ => return Err(format!("unknown record kind {} at byte {}", kind, p)),
        };
        f(rec);
    }
    Ok(idx.len())
}

// ---- the state in the estimator

/// what a column of the captured system is
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Var {
    /// calibration column j
    Cal(usize),
    /// keyrig (identifier of its frame), component 0..6
    Keyrig(i32, u8),
    Latent,
    /// frame (identifier), component 0..15
    Frame(i32, u8),
    /// a column of no variable known here (marginalized in every record)
    Other,
}

/// the normal equations of the last solve and what the records made from them need
pub struct Cap {
    /// the newest frame at the capture: a record is made only from the capture of the newest frame's solve
    pub back_id: i32,
    pub h: DMatrix<f64>,
    pub g: DVector<f64>,
    pub map: Vec<Var>,
    /// the frames and keyrigs at the capture: identifier, time, state
    pub frames: Vec<(i32, f64, Nav64)>,
    pub keyrigs: Vec<(i32, f64, Nav64)>,
    /// `dense_delta` of the calibration columns at the capture
    pub cal: Vec<f64>,
    /// columns of variables recorded from this capture (marginalized in the records that follow)
    pub recorded: Vec<bool>,
    /// frames adopted as keyrigs from this capture: their pose columns are the keyrig's
    pub adopted: Vec<i32>,
}

/// (RTS) the switch, the file, the last capture, the counts
#[derive(Default)]
pub struct Rts {
    pub on: bool,
    pub path: String,
    pub out: Option<std::io::BufWriter<std::fs::File>>,
    pub cap: Option<Box<Cap>>,
    /// (`add_frame`) the capture of the solve that runs now is decided by the caller, after the gate: `solve` sets
    /// `pending` instead of capturing (a capture that a second solve of the frame replaces is never read)
    pub defer: bool,
    pub pending: bool,
    /// RTSSTEP=1: the capture is made from the system of the solve's last iteration, moved by its step (`sys`,
    /// left by `solve`), and not from a linearization at the solve's end
    pub step: bool,
    pub sys: Option<(M, V)>,
    pub n_cap: u64,
    pub n_valid: u64,
    /// records without a conditional: the solve of the conditional failed; its columns were not in the capture; no
    /// capture of the newest frame's solve
    pub n_fail: u64,
    pub n_missing: u64,
    pub n_stale: u64,
    pub bytes: u64,
    pub write_err: bool,
    /// CALHOLD is on: before its release the states of calx.rs are under the hold (an artificial phase)
    pub hold: bool,
    /// calibration records: with a conditional, without (the solve failed), with a flagged column, with the second
    /// conditional; their bytes
    pub n_cal: u64,
    pub n_cal_fail: u64,
    pub n_cal_flag: u64,
    pub n_cal_two: u64,
    pub cal_bytes: u64,
}
impl Rts {
    fn write(&mut self, kind: u32, payload: &[u8]) {
        let res = match self.out.as_mut() {
            Some(o) => write_rec(o, kind, payload),
            None => return,
        };
        match res {
            Ok(()) => self.bytes += payload.len() as u64 + 24,
            Err(e) => {
                if !self.write_err {
                    eprintln!("RTS: cannot write to {}: {}", self.path, e);
                }
                self.write_err = true;
            }
        }
    }
}

/// what came of a record
const ST_VALID: u8 = 0;
const ST_FAIL: u8 = 1;
const ST_MISSING: u8 = 2;
const ST_STALE: u8 = 3;

impl Cap {
    fn frame_nav(&self, id: i32) -> Option<Nav64> {
        self.frames.iter().find(|x| x.0 == id).map(|x| x.2)
    }
    /// a keyrig's state at the capture; a frame adopted from this capture: the frame's
    fn keyrig_nav(&self, id: i32) -> Option<Nav64> {
        match self.keyrigs.iter().find(|x| x.0 == id) {
            Some(x) => Some(x.2),
            None if self.adopted.contains(&id) => self.frame_nav(id),
            None => None,
        }
    }
    /// the columns of these components of frame `id` (`keyrig`: of keyrig `id`, or of the pose of frame `id` when it
    /// was adopted from this capture); None when one is not in the capture or was recorded already
    fn e_cols(&self, id: i32, keyrig: bool, comps: &[usize]) -> Option<Vec<usize>> {
        let adopted = self.adopted.contains(&id);
        let mut out = Vec::with_capacity(comps.len());
        for &c in comps {
            let c8 = c as u8;
            let mut col = None;
            if keyrig {
                col = self.map.iter().position(|v| *v == Var::Keyrig(id, c8));
            }
            if col.is_none() && (!keyrig || adopted) {
                col = self.map.iter().position(|v| *v == Var::Frame(id, c8));
            }
            let col = col?;
            if self.recorded[col] {
                return None;
            }
            out.push(col);
        }
        Some(out)
    }
    /// The record of components `comps` of frame (or keyrig) `rec.id` from this capture, into `rec`. Its columns are
    /// marked as recorded whether the conditional can be solved or not (the records that follow marginalize them).
    fn record(&mut self, rec: &mut Record, keyrig: bool, comps: &[usize], cons: &[usize]) -> u8 {
        let id = rec.id;
        let ecols = match self.e_cols(id, keyrig, comps) {
            Some(c) => c,
            None => return ST_MISSING,
        };
        let state = if keyrig { self.keyrig_nav(id) } else { self.frame_nav(id) };
        let state = match state {
            Some(x) => x,
            None => return ST_MISSING,
        };
        let n = self.map.len();
        let mut is_e = vec![false; n];
        for &c in &ecols {
            is_e[c] = true;
        }
        // (a frame that becomes a keyrig: its own pose columns stay and are the keyrig's, so they enter R as the
        // keyrig of the same identifier, whose smoothed pose the backward pass has when it reaches this record; marked
        // before R is grouped, else they would be grouped as the frame itself, which has no smoothed value yet)
        if rec.kind == KIND_ADOPT {
            self.adopted.push(id);
        }
        // R by variable (frames, then keyrigs, then the calibration; each by identifier), and M
        let mut groups: BTreeMap<(u32, i32), Vec<(u32, usize)>> = BTreeMap::new();
        let mut m: Vec<usize> = Vec::new();
        for col in 0..n {
            if is_e[col] {
                continue;
            }
            if self.recorded[col] {
                m.push(col);
                continue;
            }
            match self.map[col] {
                Var::Cal(j) => {
                    if cons.contains(&j) {
                        // (design 4.1) a considered column is marginalized, never conditioned on
                        m.push(col);
                    } else {
                        groups.entry((VK_CAL, -1)).or_default().push((j as u32, col));
                    }
                }
                Var::Keyrig(k, c) => groups.entry((VK_KEYRIG, k)).or_default().push((c as u32, col)),
                Var::Frame(f, c) => {
                    if c < 6 && self.adopted.contains(&f) {
                        // (a frame adopted from this capture: its pose is the keyrig of the same identifier)
                        groups.entry((VK_KEYRIG, f)).or_default().push((c as u32, col));
                    } else {
                        groups.entry((VK_FRAME, f)).or_default().push((c as u32, col));
                    }
                }
                // (RTS, open) a column of no known variable (there should be none): marginalized
                Var::Latent | Var::Other => m.push(col),
            }
        }
        let mut r: Vec<usize> = Vec::new();
        let mut rvars: Vec<RVar> = Vec::new();
        for ((vk, vid), list) in groups {
            let value = match vk {
                VK_FRAME => self.frame_nav(vid),
                VK_KEYRIG => self.keyrig_nav(vid),
                _ => Some(Nav64::default()),
            };
            match value {
                // (no value at the capture: cannot happen, the map and the values are made together; marginalized)
                None => m.extend(list.iter().map(|x| x.1)),
                Some(nav) => {
                    let vals: Vec<f64> = if vk == VK_CAL { list.iter().map(|x| self.cal.get(x.0 as usize).copied().unwrap_or(0.0)).collect() } else { Vec::new() };
                    r.extend(list.iter().map(|x| x.1));
                    rvars.push(RVar { kind: vk, id: vid, comps: list.iter().map(|x| x.0).collect(), nav, vals });
                }
            }
        }
        for &c in &ecols {
            self.recorded[c] = true;
        }
        rec.state = state;
        match conditional(&self.h, &self.g, &ecols, &r, &m) {
            Some((e0, s)) => {
                let (ne, nr) = (ecols.len(), r.len());
                rec.valid = true;
                rec.e0 = e0.iter().copied().collect();
                rec.s = Vec::with_capacity(ne * nr);
                for i in 0..ne {
                    for j in 0..nr {
                        rec.s.push(s[(i, j)]);
                    }
                }
                rec.rvars = rvars;
                ST_VALID
            }
            None => ST_FAIL,
        }
    }
}

impl Brk {
    /// RTS=<file>: the records of the backward smoothing are written to the file (refused with lifted points and on
    /// the GPU paths). `first`: the first setup of the run (not a restart): files `<file>.seg<k>` of an earlier run
    /// are removed.
    pub fn rts_setup(&mut self, first: bool) -> Result<(), i32> {
        let path = match crate::config::env_str("RTS") {
            Some(p) if !p.is_empty() => p,
            _ => return Ok(()),
        };
        if self.w.cfg.lift {
            eprintln!("RTS (backward smoothing) is not supported with lifted points (LIFT)");
            return Err(1);
        }
        if crate::gpu::on() {
            eprintln!("RTS (backward smoothing) is not supported on the GPU paths (GPU=1)");
            return Err(1);
        }
        if first {
            let n = remove_seg_files(&path);
            if n > 0 {
                eprintln!("RTS: removed {} record file{} of an earlier run ({}.seg<k>)", n, if n == 1 { "" } else { "s" }, path);
            }
        }
        let mut out = match std::fs::File::create(&path) {
            Ok(f) => std::io::BufWriter::new(f),
            Err(e) => {
                eprintln!("RTS: cannot create {}: {}", path, e);
                return Err(1);
            }
        };
        if let Err(e) = write_header(&mut out) {
            eprintln!("RTS: cannot write to {}: {}", path, e);
            return Err(1);
        }
        eprintln!("RTS: records of the leaving frames and keyrigs and of the calibration steps to {} (backward pass: srif smooth)", path);
        self.rts = Rts { on: true, path, out: Some(out), bytes: HDR, hold: crate::config::env("CALHOLD", 0.0) > 0.0, step: crate::config::env("RTSSTEP", 0.0) > 0.0, ..Default::default() };
        if self.rts.step {
            eprintln!("RTS: RTSSTEP=1: the captures are the normal equations of the solve's last iteration with the gradient moved by the step (H dx added), not a linearization at the estimates the solve ends with; the trajectory of the run is unchanged, the records and the smoothed trajectory are not those of RTSSTEP=0");
        }
        // (the names of the calibration columns, for the calibration table of `srif smooth`)
        let names: Vec<String> = (0..self.w.n_cal).map(|j| self.w.x.names.get(j).cloned().unwrap_or_else(|| format!("c{}", j))).collect();
        self.rts.write(KIND_NAMES, &encode_names(&names));
        Ok(())
    }
    /// (end of `solve`, after the iteration loop) the normal equations at the estimates the solve ends with and the
    /// map of their columns. What the linearization leaves in the points is put back, and the cost of the solve,
    /// as for the gauge diagnostic: nothing the estimator uses afterwards changes.
    pub fn rts_capture(&mut self) {
        if !self.rts.on {
            return;
        }
        self.rts.pending = false;
        // (RTS, open) the last solve of a frame is the one captured (a second solve after the gate, or after the front
        // end's realignment, captures again); observations the gate removes without a second solve (GATEMIN) are
        // still in the captured system. The calibration columns are taken in the coordinates of `dense_delta`
        // (log of rc0' rc for a camera rotation), which the solve's step (rc exp(d)) follows only to first order.
        let _t = Tic::new("b:rts");
        let (h, g) = match self.rts.sys.take() {
            // (RTSSTEP=1) the system `solve` left: nothing is linearized, nothing to put back
            Some(sys) => sys,
            None => {
                let sv: Vec<(M3, V3, Real, Real)> = self.pt.values().map(|p| (p.minv, p.bp, p.sr, p.c0)).collect();
                let cost = self.sv.buf.cost;
                let (h, g) = self.linearize(0.0);
                self.sv.buf.cost = cost;
                for (p, s) in self.pt.values_mut().zip(sv) {
                    p.minv = s.0;
                    p.bp = s.1;
                    p.sr = s.2;
                    p.c0 = s.3;
                }
                (h, g)
            }
        };
        let _tcp = Tic::new("b:rts:copy");
        let w = &self.w;
        let n = h.nrows();
        // the column map: [calibration | keyrigs | latents | block frames] of the dense part, the raw frames behind
        let mut map = vec![Var::Other; n];
        for (j, v) in map.iter_mut().enumerate().take(w.n_cal) {
            *v = Var::Cal(j);
        }
        for r in w.hist.rigs.iter().filter(|r| r.alive) {
            for c in 0..6 {
                if r.fr.col + c < n {
                    map[r.fr.col + c] = Var::Keyrig(r.fr.id, c as u8);
                }
            }
        }
        let l0 = w.n_cal + w.n_hc;
        for a in 0..w.n_lat {
            if l0 + a < n {
                map[l0 + a] = Var::Latent;
            }
        }
        for (i, f) in w.fr.iter().enumerate() {
            let o = w.off[i];
            for c in 0..15 {
                if o + c < n {
                    map[o + c] = Var::Frame(f.id, c as u8);
                }
            }
        }
        let dl = w.dense_delta();
        let cap = Cap {
            back_id: w.fr.back().map(|f| f.id).unwrap_or(i32::MIN),
            h: DMatrix::from_iterator(n, n, h.as_slice().iter().map(|&x| f64::from(x))),
            g: DVector::from_iterator(n, g.iter().map(|&x| f64::from(x))),
            map,
            frames: w.fr.iter().map(|f| (f.id, f.t, Nav64::of(&f.x))).collect(),
            keyrigs: w.hist.rigs.iter().filter(|r| r.alive).map(|r| (r.fr.id, r.fr.t, Nav64::of(&r.fr.x))).collect(),
            cal: (0..w.n_cal.min(dl.len())).map(|j| f64::from(dl[j])).collect(),
            recorded: vec![false; n],
            adopted: Vec::new(),
        };
        self.rts.cap = Some(Box::new(cap));
        self.rts.n_cap += 1;
    }
    /// (`add_frame`, after the gate of the newest frame) the capture `solve` left to its caller. `again`: the solve of
    /// the frame is repeated, and the capture at its end replaces this one before any record is made from it: it is
    /// not made (it is counted, as the capture it stands for). Otherwise it is made here: nothing a capture reads has
    /// changed since the solve ended (the caller sees to that).
    pub fn rts_capture_pending(&mut self, again: bool) {
        if !self.rts.on || !self.rts.pending {
            return;
        }
        self.rts.pending = false;
        if again {
            self.rts.n_cap += 1;
            self.rts.sys = None;
        } else {
            self.rts_capture();
        }
    }
    /// (`elim_frame`) the record of frame fi before it leaves: all its 15 scalars, or (`adopt`: it becomes a keyrig)
    /// its velocity and biases
    pub fn rts_frame(&mut self, fi: usize, adopt: bool) {
        if !self.rts.on {
            return;
        }
        let (id, t, x) = {
            let f = &self.w.fr[fi];
            (f.id, f.t, f.x)
        };
        let comps: Vec<usize> = if adopt { (6..15).collect() } else { (0..15).collect() };
        self.rts_record(if adopt { KIND_ADOPT } else { KIND_LEAVE }, id, t, &x, false, &comps);
    }
    /// (`hist_drop`) the record of the keyrig in `slot` before its 6 scalars are eliminated
    pub fn rts_keyrig(&mut self, slot: usize) {
        if !self.rts.on {
            return;
        }
        let (id, t, x) = {
            let r = &self.w.hist.rigs[slot];
            (r.fr.id, r.fr.t, r.fr.x)
        };
        self.rts_record(KIND_KEYRIG, id, t, &x, true, &[0, 1, 2, 3, 4, 5]);
    }
    fn rts_record(&mut self, kind: u32, id: i32, t: f64, now: &Nav, keyrig: bool, comps: &[usize]) {
        let _t = Tic::new("b:rts");
        // (design 4.4: the considered calibration columns, from the consider states)
        let cons: Vec<usize> = self.cons_cols().to_vec();
        let back = self.w.fr.back().map(|f| f.id).unwrap_or(i32::MIN);
        // (the epoch: the newest frame at the capture, which is the newest frame now when the record is made from it)
        let mut rec = Record { kind, id, epoch: back, t, ecomps: comps.iter().map(|&c| c as u32).collect(), state: Nav64::of(now), ..Default::default() };
        // (RTS, open) a record is made only from the capture of the solve of the newest frame: a frame that leaves
        // in a slide without such a solve (the start, while the alignment is pending) gets a record without a
        // conditional, and the backward pass keeps its causal line
        let fresh = self.rts.cap.as_ref().map(|c| c.back_id == back).unwrap_or(false);
        let st = if fresh {
            let cap = self.rts.cap.as_mut().unwrap();
            cap.record(&mut rec, keyrig, comps, &cons)
        } else {
            ST_STALE
        };
        match st {
            ST_VALID => self.rts.n_valid += 1,
            ST_FAIL => self.rts.n_fail += 1,
            ST_MISSING => self.rts.n_missing += 1,
            _ => self.rts.n_stale += 1,
        }
        self.rts.write(kind, &rec.encode());
    }
    /// (`cal_walk`, `cal_inflate`: the stack is filled, the old copy not yet eliminated) the calibration record of
    /// this step (design 8.1) from the stack `s`, columns `[c | c' | rest | rhs]` (`c` the old copy, `c'` the new
    /// one, `rest` the dense columns behind the calibration): `H = A' A`, `g = A' (A v - rhs)` with A the columns
    /// before rhs and v the present values (`dense_delta`; both copies have the present calibration entries). E: the
    /// old copy's columns that are not considered; R: the new copy's that are not, the keyrigs, the block frames; M:
    /// latents, the considered columns of both copies, columns of no known variable. A column of E is flagged as
    /// artificial phase when it is a state of calx.rs under the safe start's hold (CALHOLD, before its release) or
    /// opening (`open_now`). Nothing the estimator uses changes.
    pub fn rts_cal(&mut self, s: &M, sub: u32) {
        if !self.rts.on {
            return;
        }
        let _t = Tic::new("b:rtscal");
        let cons: Vec<usize> = self.cons_cols().to_vec();
        let w = &self.w;
        let (nc, k) = (w.n_cal, w.k);
        let n = k + nc;
        if nc == 0 || nc > k || s.ncols() != n + 1 {
            return;
        }
        // the dense columns: [calibration | keyrigs | latents | block frames]; in the stack, dense column d >= nc is
        // column nc + d
        let mut map = vec![Var::Other; k];
        for (j, v) in map.iter_mut().enumerate().take(nc) {
            *v = Var::Cal(j);
        }
        for r in w.hist.rigs.iter().filter(|r| r.alive) {
            for c in 0..6 {
                if r.fr.col + c < k {
                    map[r.fr.col + c] = Var::Keyrig(r.fr.id, c as u8);
                }
            }
        }
        let l0 = nc + w.n_hc;
        for a in 0..w.n_lat {
            if l0 + a < k {
                map[l0 + a] = Var::Latent;
            }
        }
        for f in w.fr.iter().filter(|f| f.blk) {
            for c in 0..15 {
                if f.col + c < k {
                    map[f.col + c] = Var::Frame(f.id, c as u8);
                }
            }
        }
        let dl = w.dense_delta();
        let mut v = DVector::<f64>::zeros(n);
        for j in 0..nc {
            v[j] = f64::from(dl[j]);
            v[nc + j] = f64::from(dl[j]);
        }
        for d in nc..k {
            v[nc + d] = f64::from(dl[d]);
        }
        let _tg = Tic::new("b:rc:gram");
        let a = DMatrix::<f64>::from_iterator(s.nrows(), n, s.as_slice()[..s.nrows() * n].iter().map(|&x| f64::from(x)));
        let rhs = DVector::<f64>::from_iterator(s.nrows(), (0..s.nrows()).map(|i| f64::from(s[(i, n)])));
        let h = gram_cols(&a);
        let g = a.tr_mul(&(&a * &v - rhs));
        drop(_tg);
        let _tc = Tic::new("b:rc:cond");
        // the artificial phase of the safe start. (RTS, open) read as: CALHOLD on and not yet released (the release
        // step itself, `cal_inflate`, still in it), or the opening (`open_now`), for the states of calx.rs only; a
        // CALRESET without CALHOLD and the pin of CALPIN are not flagged. Not recorded at all: the shift of the values
        // by CALMEAN between two steps (`calx_mean_to`, off in the profiles)
        let phase =(self.rts.hold && w.x.reset_s > 0.0 && !w.x.reset_done) || w.x.open_now;
        // (RTS, open) the record is labelled with the epoch it gives (the newest frame now, whose solve had the old
        // copy) instead of the frame being added (not known here); the order of the file is the same
        let (prev, t) = w.fr.back().map(|f| (f.id, f.t)).unwrap_or((i32::MIN, 0.0));
        let mut rec = CalRecord { prev, t, sub, ..Default::default() };
        let mut e: Vec<usize> = Vec::new();
        let mut m: Vec<usize> = Vec::new();
        let mut groups: BTreeMap<(u32, i32), Vec<(u32, usize)>> = BTreeMap::new();
        for j in 0..nc {
            if cons.contains(&j) {
                // (design 4.1) a considered column is marginalized, both copies
                m.push(j);
                m.push(nc + j);
                continue;
            }
            e.push(j);
            rec.cols.push(j as u32);
            rec.vals.push(v[j]);
            rec.flags.push(phase && w.x.value(j).is_some());
            groups.entry((VK_CAL, -1)).or_default().push((j as u32, nc + j));
        }
        for d in nc..k {
            match map[d] {
                Var::Keyrig(id, c) => groups.entry((VK_KEYRIG, id)).or_default().push((c as u32, nc + d)),
                Var::Frame(id, c) => groups.entry((VK_FRAME, id)).or_default().push((c as u32, nc + d)),
                // (RTS, open) a column of no known variable (there should be none): marginalized
                _ => m.push(nc + d),
            }
        }
        let mut r: Vec<usize> = Vec::new();
        for ((vk, vid), list) in groups {
            let nav = match vk {
                VK_FRAME => w.fr.iter().find(|f| f.id == vid).map(|f| Nav64::of(&f.x)),
                VK_KEYRIG => w.hist.rigs.iter().find(|q| q.alive && q.fr.id == vid).map(|q| Nav64::of(&q.fr.x)),
                _ => Some(Nav64::default()),
            };
            match nav {
                // (no value: cannot happen, the map is made from the same lists; marginalized)
                None => m.extend(list.iter().map(|x| x.1)),
                Some(nav) => {
                    let vals: Vec<f64> = if vk == VK_CAL { list.iter().map(|x| v[x.0 as usize]).collect() } else { Vec::new() };
                    r.extend(list.iter().map(|x| x.1));
                    rec.rvars.push(RVar { kind: vk, id: vid, comps: list.iter().map(|x| x.0).collect(), nav, vals });
                }
            }
        }
        let nflag = rec.n_flagged();
        let ne = e.len();
        let mut ok = false;
        if let Some((e0, sm)) = conditional(&h, &g, &e, &r, &m) {
            ok = true;
            rec.e0 = e0.iter().copied().collect();
            rec.s = Vec::with_capacity(ne * r.len());
            for i in 0..ne {
                for j in 0..r.len() {
                    rec.s.push(sm[(i, j)]);
                }
            }
            if nflag > 0 && nflag < ne {
                // (mixed flags) the columns without the flag given R and the flagged columns, for the backward pass,
                // which carries the flagged columns through the artificial phase. (RTS, open) the design does not say what the other columns of a flagged record take; this is the
                // consistent reading: conditioned on the flagged columns at their carried values, not on the hold
                // prior they have in the memory
                let e2: Vec<usize> = e.iter().zip(&rec.flags).filter(|x| !*x.1).map(|x| *x.0).collect();
                let r2: Vec<usize> = r.iter().copied().chain(e.iter().zip(&rec.flags).filter(|x| *x.1).map(|x| *x.0)).collect();
                match conditional(&h, &g, &e2, &r2, &m) {
                    Some((e02, s2)) => {
                        rec.cols2 = e2.iter().map(|&j| j as u32).collect();
                        rec.e02 = e02.iter().copied().collect();
                        for i in 0..e2.len() {
                            for j in 0..r2.len() {
                                rec.s2.push(s2[(i, j)]);
                            }
                        }
                    }
                    None => ok = false,
                }
            }
        }
        if ok {
            rec.valid = true;
        } else {
            rec.e0.clear();
            rec.s.clear();
            rec.rvars.clear();
            rec.cols2.clear();
            rec.e02.clear();
            rec.s2.clear();
        }
        self.rts.n_cal += 1;
        if !ok {
            self.rts.n_cal_fail += 1;
        }
        if nflag > 0 {
            self.rts.n_cal_flag += 1;
        }
        if !rec.cols2.is_empty() {
            self.rts.n_cal_two += 1;
        }
        let pl = rec.encode();
        self.rts.cal_bytes += pl.len() as u64 + 24;
        self.rts.write(KIND_CAL, &pl);
    }
    /// (a restart after a divergence or a loss of tracking ends segment `seg`, which is kept) the map of its world
    /// into the trajectory's frame is written, the file closed and renamed `<file>.seg<seg>`; the next segment's
    /// setup makes `<file>` again
    pub fn rts_end_segment(&mut self, seg: usize, xf: &crate::restart::Yaw) {
        if !self.rts.on {
            return;
        }
        self.rts.write(KIND_XF, &SegXf::of(seg, xf).encode());
        let flushed = match self.rts.out.take() {
            Some(mut o) => o.flush().is_ok(),
            None => false,
        };
        self.rts.on = false;
        let to = seg_file_name(&self.rts.path, seg);
        let renamed = std::fs::rename(&self.rts.path, &to);
        let r = &self.rts;
        eprintln!(
            "RTS: segment {} ends: records {} with a conditional, {} without, calibration records {}; {} MB kept as {}{}",
            seg,
            r.n_valid,
            r.n_fail + r.n_missing + r.n_stale,
            r.n_cal,
            crate::fmt::g6(r.bytes as f64 / 1e6),
            to,
            match (&renamed, flushed && !r.write_err) {
                (Ok(()), true) => String::new(),
                (Ok(()), false) => " (WRITE FAILED)".to_string(),
                (Err(e), _) => format!(" (RENAME FAILED: {})", e),
            }
        );
    }
    /// (end of the run) the final record: the frames and keyrigs still present, the calibration; the file is flushed.
    /// `xf`: (a run of several segments) the last segment's index and map, written before the final record.
    pub fn rts_final(&mut self, xf: Option<(usize, &crate::restart::Yaw)>) {
        if !self.rts.on {
            return;
        }
        if let Some((seg, y)) = xf {
            self.rts.write(KIND_XF, &SegXf::of(seg, y).encode());
        }
        let w = &self.w;
        let dl = w.dense_delta();
        let fin = Final {
            frames: w.fr.iter().map(|f| (f.id, f.t, Nav64::of(&f.x))).collect(),
            keyrigs: w.hist.rigs.iter().filter(|r| r.alive).map(|r| (r.fr.id, r.fr.t, Nav64::of(&r.fr.x))).collect(),
            cal: (0..w.n_cal.min(dl.len())).map(|j| f64::from(dl[j])).collect(),
        };
        self.rts.write(KIND_FINAL, &fin.encode());
        let flushed = match self.rts.out.as_mut() {
            Some(o) => o.flush().is_ok(),
            None => false,
        };
        let r = &self.rts;
        eprintln!(
            "RTS: records {} with a conditional, {} without (solve failed {}, columns not in the capture {}, no capture of the newest frame's solve {}); captures {}; {} MB to {}{}",
            r.n_valid,
            r.n_fail + r.n_missing + r.n_stale,
            r.n_fail,
            r.n_missing,
            r.n_stale,
            r.n_cap,
            crate::fmt::g6(r.bytes as f64 / 1e6),
            r.path,
            if flushed && !r.write_err { "" } else { " (WRITE FAILED)" }
        );
        eprintln!(
            "RTS: calibration records {} ({} without a conditional, {} with a column in the artificial phase, {} with the second conditional), {} MB",
            r.n_cal,
            r.n_cal_fail,
            r.n_cal_flag,
            r.n_cal_two,
            crate::fmt::g6(r.cal_bytes as f64 / 1e6)
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn rnd(s: &mut u64) -> f64 {
        *s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((*s >> 11) as f64) / ((1u64 << 53) as f64) - 0.5
    }
    fn spd(s: &mut u64, n: usize) -> DMatrix<f64> {
        let a = DMatrix::<f64>::from_fn(n + 4, n, |_, _| rnd(&mut *s));
        a.transpose() * &a + DMatrix::<f64>::identity(n, n) * 0.05
    }
    /// `gram_cols` is `tr_mul` bit for bit: on a dense matrix, and on the stack of a calibration step (a triangular
    /// block, columns of zeros, a few dense rows under it)
    #[test]
    fn gram_cols_is_tr_mul() {
        let mut s = 11u64;
        for &(m, n) in &[(1usize, 1usize), (7, 3), (8, 5), (37, 21), (83, 80), (130, 97)] {
            let a = DMatrix::<f64>::from_fn(m, n, |_, _| rnd(&mut s));
            let (h, want) = (gram_cols(&a), a.tr_mul(&a));
            assert!(h.iter().zip(want.iter()).all(|(x, y)| x.to_bits() == y.to_bits()), "dense {} x {}", m, n);
        }
        for &(k, nc) in &[(40usize, 6usize), (97, 12), (150, 30)] {
            // columns [c | c' | rest], rows [triangular block (k) | walk rows (nc)]
            let (m, n) = (k + nc, k + nc);
            let mut a = DMatrix::<f64>::zeros(m, n);
            for j in 0..k {
                let col = if j < nc { j } else { nc + j };
                for i in 0..=j {
                    // (a few exact zeros inside the triangle, of both signs)
                    a[(i, col)] = if (i + 3 * j) % 11 == 0 { if j % 2 == 0 { 0.0 } else { -0.0 } } else { rnd(&mut s) };
                }
            }
            for j in 0..nc {
                let v = 1.0 + rnd(&mut s);
                a[(k + j, j)] = -v;
                a[(k + j, nc + j)] = v;
            }
            let (h, want) = (gram_cols(&a), a.tr_mul(&a));
            assert!(h.iter().zip(want.iter()).all(|(x, y)| x.to_bits() == y.to_bits()), "stack {} {}", k, nc);
        }
    }
    fn pick(h: &DMatrix<f64>, a: &[usize], b: &[usize]) -> DMatrix<f64> {
        DMatrix::from_fn(a.len(), b.len(), |i, j| h[(a[i], b[j])])
    }
    fn pickv(g: &DVector<f64>, a: &[usize]) -> DVector<f64> {
        DVector::from_iterator(a.len(), a.iter().map(|&i| g[i]))
    }
    /// the conditional by the definition: the Schur complement of (H + EPS I, g) over M, then E given R
    fn direct(h: &DMatrix<f64>, g: &DVector<f64>, e: &[usize], r: &[usize], m: &[usize]) -> (DVector<f64>, DMatrix<f64>) {
        let n = h.nrows();
        let hr = h.clone() + DMatrix::<f64>::identity(n, n) * EPS;
        let er: Vec<usize> = e.iter().chain(r.iter()).copied().collect();
        let (mut hs, mut gs) = (pick(&hr, &er, &er), pickv(g, &er));
        if !m.is_empty() {
            let mi = pick(&hr, m, m).try_inverse().unwrap();
            let x = pick(&hr, &er, m) * &mi;
            hs -= &x * pick(&hr, m, &er);
            gs -= &x * pickv(g, m);
        }
        let (ne, nr) = (e.len(), r.len());
        let hee = DMatrix::from_fn(ne, ne, |i, j| hs[(i, j)]);
        let her = DMatrix::from_fn(ne, nr, |i, j| hs[(i, ne + j)]);
        let ge = DVector::from_iterator(ne, (0..ne).map(|i| gs[i]));
        let hi = hee.try_inverse().unwrap();
        (-(&hi * &ge), -(&hi * &her))
    }
    /// (e0, S) of `conditional` against the definition, with and without marginalized columns, E and M spread
    /// over the columns
    #[test]
    fn conditional_against_dense() {
        let mut s = 5u64;
        for case in 0..6 {
            let n = 14;
            let h = spd(&mut s, n);
            let g = DVector::from_iterator(n, (0..n).map(|_| rnd(&mut s)));
            let e: Vec<usize> = if case % 2 == 0 { vec![3, 4, 5] } else { vec![1, 6, 9, 13] };
            let m: Vec<usize> = match case / 2 {
                0 => vec![],
                1 => vec![0, 7, 12],
                _ => vec![2, 8],
            };
            let r: Vec<usize> = (0..n).filter(|c| !e.contains(c) && !m.contains(c)).collect();
            let (e0, sm) = conditional(&h, &g, &e, &r, &m).unwrap();
            let (e0d, smd) = direct(&h, &g, &e, &r, &m);
            let sc = 1.0 + e0d.amax() + smd.amax();
            assert!((&e0 - &e0d).amax() < 1e-10 * sc, "case {}: e0 {} against {}", case, e0, e0d);
            assert!((&sm - &smd).amax() < 1e-10 * sc, "case {}: S differs by {}", case, (&sm - &smd).amax());
            // and the meaning: at R moved by dr, e0 + S dr minimizes the quadratic over E and M (no EPS: within it)
            let dr = DVector::from_iterator(r.len(), (0..r.len()).map(|_| rnd(&mut s)));
            let de = &e0 + &sm * &dr;
            let q: Vec<usize> = e.iter().chain(m.iter()).copied().collect();
            let rhs = -(pickv(&g, &q) + pick(&h, &q, &r) * &dr);
            let xq = pick(&h, &q, &q).try_inverse().unwrap() * rhs;
            for a in 0..e.len() {
                assert!((xq[a] - de[a]).abs() < 1e-6 * (1.0 + xq[a].abs()), "case {}: minimum {} against {}", case, xq[a], de[a]);
            }
        }
    }
    /// `conditional` with a right-hand side large enough for the parallel parts gives the numbers of the solve of
    /// the whole right-hand side at once, bit for bit
    #[test]
    fn conditional_parallel_same_bits() {
        let mut s = 5u64;
        let n = 230;
        let a = DMatrix::<f64>::from_fn(n + 20, n, |_, _| rnd(&mut s));
        let h = a.tr_mul(&a);
        let g = DVector::from_iterator(n, (0..n).map(|_| rnd(&mut s)));
        let e: Vec<usize> = (40..55).collect();
        let m: Vec<usize> = (100..215).collect();
        let r: Vec<usize> = (0..n).filter(|c| !e.contains(c) && !m.contains(c)).collect();
        let q: Vec<usize> = e.iter().chain(m.iter()).copied().collect();
        assert!(q.len() * (r.len() + 1) >= COND_PAR_MIN);
        let (e0, sm) = conditional(&h, &g, &e, &r, &m).unwrap();
        // the solve as it was: the whole right-hand side at once
        let mut aq = pick(&h, &q, &q);
        for i in 0..q.len() {
            aq[(i, i)] += EPS;
        }
        let mut b = DMatrix::<f64>::zeros(q.len(), r.len() + 1);
        for (i, &qi) in q.iter().enumerate() {
            b[(i, 0)] = -g[qi];
            for (j, &rj) in r.iter().enumerate() {
                b[(i, j + 1)] = -h[(qi, rj)];
            }
        }
        let x = aq.cholesky().unwrap().solve(&b);
        for i in 0..e.len() {
            assert_eq!(e0[i].to_bits(), x[(i, 0)].to_bits());
            for j in 0..r.len() {
                assert_eq!(sm[(i, j)].to_bits(), x[(i, j + 1)].to_bits(), "S {} {}", i, j);
            }
        }
    }
    /// a record through the file format and back
    #[test]
    fn record_round_trip() {
        let mut s = 9u64;
        let nav = |s: &mut u64| {
            let mut x = Nav64::default();
            x.p = Vector3::new(rnd(s), rnd(s), rnd(s));
            x.v = Vector3::new(rnd(s), rnd(s), rnd(s));
            x.r = exp64(&Vector3::new(rnd(s), rnd(s), rnd(s)));
            x
        };
        let rec = Record {
            kind: KIND_ADOPT,
            id: 42,
            epoch: 44,
            t: 1234.5678901234,
            valid: true,
            ecomps: (6..15).collect(),
            state: nav(&mut s),
            e0: (0..9).map(|_| rnd(&mut s)).collect(),
            rvars: vec![
                RVar { kind: VK_FRAME, id: 43, comps: (0..15).collect(), nav: nav(&mut s), vals: vec![] },
                RVar { kind: VK_KEYRIG, id: 42, comps: (0..6).collect(), nav: nav(&mut s), vals: vec![] },
                RVar { kind: VK_CAL, id: -1, comps: vec![0, 1, 4], nav: Nav64::default(), vals: vec![0.1, -0.2, 0.3] },
            ],
            s: (0..9 * 24).map(|_| rnd(&mut s)).collect(),
        };
        let fin = Final { frames: vec![(43, 1.5, nav(&mut s))], keyrigs: vec![(42, 1.0, nav(&mut s))], cal: vec![0.5, 0.25] };
        let cal = CalRecord {
            prev: 43,
            t: 1234.6,
            sub: SUB_RELEASE,
            valid: true,
            cols: vec![0, 1, 4],
            vals: vec![0.5, -0.5, 0.125],
            flags: vec![true, false, false],
            e0: vec![0.01, 0.02, 0.03],
            rvars: vec![
                RVar { kind: VK_FRAME, id: 43, comps: (0..15).collect(), nav: nav(&mut s), vals: vec![] },
                RVar { kind: VK_CAL, id: -1, comps: vec![0, 1, 4], nav: Nav64::default(), vals: vec![0.5, -0.5, 0.125] },
            ],
            s: (0..3 * 18).map(|_| rnd(&mut s)).collect(),
            cols2: vec![1, 4],
            e02: vec![0.04, 0.05],
            s2: (0..2 * 19).map(|_| rnd(&mut s)).collect(),
        };
        let names = vec!["r0.0".to_string(), "i0.f".to_string()];
        let mut file: Vec<u8> = Vec::new();
        write_header(&mut file).unwrap();
        write_rec(&mut file, KIND_NAMES, &encode_names(&names)).unwrap();
        write_rec(&mut file, KIND_CAL, &cal.encode()).unwrap();
        write_rec(&mut file, KIND_ADOPT, &rec.encode()).unwrap();
        write_rec(&mut file, KIND_FINAL, &fin.encode()).unwrap();
        // (a record cut off at the end is left out)
        file.extend_from_slice(&REC[..]);
        let mut got: Vec<Rec> = Vec::new();
        let n = read_rev(&mut std::io::Cursor::new(file.clone()), |r| got.push(r)).unwrap();
        assert_eq!(n, 4);
        match (&got[2], &got[3]) {
            (Rec::Cal(c), Rec::Names(nm)) => {
                assert_eq!(nm, &names);
                assert_eq!((c.prev, c.t, c.sub, c.valid), (43, 1234.6, SUB_RELEASE, true));
                assert_eq!((&c.cols, &c.vals, &c.flags), (&cal.cols, &cal.vals, &cal.flags));
                assert_eq!((&c.e0, &c.s, &c.cols2, &c.e02, &c.s2), (&cal.e0, &cal.s, &cal.cols2, &cal.e02, &cal.s2));
                assert_eq!(c.rvars.len(), 2);
                assert_eq!(c.rvars[0].nav.r, cal.rvars[0].nav.r);
                assert_eq!(c.rvars[1].vals, cal.rvars[1].vals);
            }
            _ => panic!("calibration and names records in the wrong order"),
        }
        // (a file of the earlier version is refused)
        let mut old = file.clone();
        old[8] = 1;
        assert!(read_rev(&mut std::io::Cursor::new(old), |_| ()).is_err());
        match (&got[0], &got[1]) {
            (Rec::Final(f), Rec::Frame(r)) => {
                assert_eq!(r.epoch, 44);
                assert_eq!(f.frames.len(), 1);
                assert_eq!(f.keyrigs[0].0, 42);
                assert_eq!(f.cal, fin.cal);
                assert_eq!(f.frames[0].2.r, fin.frames[0].2.r);
                assert_eq!(r.kind, KIND_ADOPT);
                assert_eq!((r.id, r.t, r.valid), (42, rec.t, true));
                assert_eq!(r.ecomps, rec.ecomps);
                assert_eq!(r.e0, rec.e0);
                assert_eq!(r.s, rec.s);
                assert_eq!(r.rvars.len(), 3);
                assert_eq!(r.rvars[2].vals, rec.rvars[2].vals);
                assert_eq!(r.rvars[0].nav.p, rec.rvars[0].nav.p);
                assert_eq!(r.rvars[1].nav.r, rec.rvars[1].nav.r);
                assert_eq!(r.state.v, rec.state.v);
            }
            _ => panic!("records in the wrong order"),
        }
    }
    /// plus and minus are inverse to each other, also for large attitude differences
    #[test]
    fn plus_minus() {
        let mut s = 3u64;
        for _ in 0..20 {
            let mut x = Nav64::default();
            x.r = exp64(&Vector3::new(6.0 * rnd(&mut s), 6.0 * rnd(&mut s), 6.0 * rnd(&mut s)));
            x.p = Vector3::new(rnd(&mut s), rnd(&mut s), rnd(&mut s));
            let mut d = [0.0f64; 15];
            for (i, v) in d.iter_mut().enumerate() {
                *v = if (3..6).contains(&i) { 2.0 * rnd(&mut s) } else { rnd(&mut s) };
            }
            let y = x.plus(&d);
            let d2 = y.minus(&x);
            for i in 0..15 {
                assert!((d[i] - d2[i]).abs() < 1e-12, "component {}: {} against {}", i, d[i], d2[i]);
            }
        }
    }
}
