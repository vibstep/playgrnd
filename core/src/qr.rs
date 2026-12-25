//! The factorizations brk.cpp uses, written as Eigen 3.4 does them where the way matters for the result (signs of the
//! triangular factor, pivoting order of the LDL' factorization, rank decisions of the 3x3 LU): Householder
//! triangularization (`partialQR`, `triQR`), Cholesky, the pivoted LDL' of `ldlt()`, the full-pivoting LU of a 3x3
//! matrix with Eigen's estimate of the reciprocal condition number, and the symmetric eigen-decomposition.
//! All orthogonal transformations are Householder reflections; Givens rotations would give the same factors.
use crate::Real;
use crate::mat::*;

/// The shortest reflector whose zero blocks are looked for (`partial_qr`, `tri_qr_in_place`: the reflections that skip
/// the blocks of 16 entries of a reflector that are zero; the same numbers either way).
const SPARSE_MIN: usize = 96;

/// Householder triangularization of the first np columns of T; all columns are transformed. Returns the number of pivot
/// rows: the rows below them have nothing in the first np columns.
pub fn partial_qr(t: &mut M, np: usize, tol: Real) -> usize {
    let (m, n) = t.shape();
    if m == 0 {
        return 0;
    }
    let data = t.as_mut_slice();
    let scale = amax_slice(&data[..np.min(n) * m]);
    let mut piv = 0;
    let mut v = vec![0.0; m];
    let mut nzb: Vec<usize> = Vec::new();
    for c in 0..np {
        if piv >= m {
            break;
        }
        let len = m - piv;
        let nrm = sq_norm(&data[c * m + piv..(c + 1) * m]).sqrt();
        if !(nrm > tol * scale) || nrm == 0.0 {
            for x in &mut data[c * m + piv..(c + 1) * m] {
                *x = 0.0;
            }
            continue;
        }
        if len > 1 {
            let v = &mut v[..len];
            v.copy_from_slice(&data[c * m + piv..(c + 1) * m]);
            let alpha = if v[0] > 0.0 { -nrm } else { nrm };
            v[0] -= alpha;
            let vn2 = sq_norm(v);
            if vn2 > 0.0 {
                let k = 2.0 / vn2;
                // (a reflector that is mostly zeros, as under a triangular block: only its blocks with a nonzero
                //  entry are visited; the same numbers, `dot_blk`)
                //  (short reflectors, as those of a point's rows: the plain loop, without looking)
                let sparse = len >= SPARSE_MIN && {
                    nz_blocks16(v, &mut nzb);
                    4 * 16 * nzb.len() <= 3 * len
                };
                if sparse {
                    for j in c..n {
                        let cj = &mut data[j * m + piv..(j + 1) * m];
                        let w = k * dot_blk(v, cj, &nzb);
                        axpy_blk(cj, -w, v, &nzb);
                    }
                } else {
                    for j in c..n {
                        let cj = &mut data[j * m + piv..(j + 1) * m];
                        let w = k * dot(v, cj);
                        axpy(cj, -w, v);
                    }
                }
            }
            data[c * m + piv] = alpha;
            for x in &mut data[c * m + piv + 1..(c + 1) * m] {
                *x = 0.0;
            }
        }
        piv += 1;
    }
    piv
}

/// The triangular factor of S (`HouseholderQR<M>(S).matrixQR().triangularView<Upper>()`): same shape as S, zero below
/// the diagonal. Reflections as Eigen's makeHouseholder: the diagonal entry takes the sign opposite to the one it had.
pub fn tri_qr(s: &M) -> M {
    let mut r = s.clone();
    tri_qr_in_place(&mut r);
    r
}
pub fn tri_qr_in_place(r: &mut M) {
    let (m, n) = r.shape();
    let size = m.min(n);
    let data = r.as_mut_slice();
    let mut ess = vec![0.0; m];
    let mut nzb: Vec<usize> = Vec::new();
    for k in 0..size {
        let c0 = data[k * m + k];
        let tail_sq = sq_norm(&data[k * m + k + 1..(k + 1) * m]);
        if tail_sq <= Real::MIN_POSITIVE {
            // no reflection: the column is already triangular (tau = 0, beta = c0)
            for x in &mut data[k * m + k + 1..(k + 1) * m] {
                *x = 0.0;
            }
            continue;
        }
        let mut beta = (c0 * c0 + tail_sq).sqrt();
        if c0 >= 0.0 {
            beta = -beta;
        }
        let len = m - k - 1;
        let e = &mut ess[..len];
        let den = c0 - beta;
        for (ei, x) in e.iter_mut().zip(&data[k * m + k + 1..(k + 1) * m]) {
            *ei = x / den;
        }
        let tau = (beta - c0) / beta;
        data[k * m + k] = beta;
        for x in &mut data[k * m + k + 1..(k + 1) * m] {
            *x = 0.0;
        }
        // (a reflector that is mostly zeros, as when rows are stacked under a triangular block: only its blocks with
        //  a nonzero entry are visited; the same numbers, `dot_blk`)
        //  (short reflectors: the plain loop, without looking)
        let sparse = len >= SPARSE_MIN && {
            nz_blocks16(e, &mut nzb);
            4 * 16 * nzb.len() <= 3 * len
        };
        if sparse {
            for j in k + 1..n {
                let cj = &mut data[j * m + k..(j + 1) * m];
                let tmp = dot_blk(e, &cj[1..], &nzb) + cj[0];
                cj[0] -= tau * tmp;
                axpy_blk(&mut cj[1..], -tau * tmp, e, &nzb);
            }
        } else {
            for j in k + 1..n {
                let cj = &mut data[j * m + k..(j + 1) * m];
                let tmp = dot(e, &cj[1..]) + cj[0];
                cj[0] -= tau * tmp;
                axpy(&mut cj[1..], -tau * tmp, e);
            }
        }
    }
    // (the entries below the diagonal are zero already; columns beyond the last reflection keep rows below `size` only
    //  when m > n, which the loop has cleared)
}

/// Lower Cholesky factor (`llt().matrixL()`, unblocked as Eigen does below 32 columns; the same arithmetic above).
/// As in Eigen a matrix that is not positive definite stops the factorization where the pivot fails.
pub fn llt_lower(a: &M) -> M {
    let n = a.nrows();
    let mut l = a.clone();
    for k in 0..n {
        let mut x = l[(k, k)];
        for j in 0..k {
            x -= l[(k, j)] * l[(k, j)];
        }
        if x <= 0.0 {
            break;
        }
        x = x.sqrt();
        l[(k, k)] = x;
        for i in k + 1..n {
            let mut s = l[(i, k)];
            for j in 0..k {
                s -= l[(i, j)] * l[(k, j)];
            }
            l[(i, k)] = s / x;
        }
    }
    for j in 0..n {
        for i in 0..j {
            l[(i, j)] = 0.0;
        }
    }
    l
}
/// L^-1 for a lower triangular L (`matrixL().solve(Identity)`)
pub fn lower_inverse(l: &M) -> M {
    let n = l.nrows();
    let mut x = M::identity(n, n);
    for c in 0..n {
        for i in 0..n {
            let mut s = x[(i, c)];
            for j in 0..i {
                s -= l[(i, j)] * x[(j, c)];
            }
            x[(i, c)] = s / l[(i, i)];
        }
    }
    x
}
/// `cov.llt().matrixL().solve(Identity)`: the whitening matrix L^-1 of a covariance
pub fn whiten(cov: &M) -> M {
    lower_inverse(&llt_lower(cov))
}
/// solve R X = B for an upper triangular R (n x n), B with n rows
pub fn upper_solve(r: &M, b: &M) -> M {
    let n = r.nrows();
    let mut x = b.clone();
    let nr = x.nrows();
    let xs = x.as_mut_slice();
    for c in 0..b.ncols() {
        let xc = &mut xs[c * nr..(c + 1) * nr];
        for i in (0..n).rev() {
            let t = xc[i] / r[(i, i)];
            xc[i] = t;
            if t != 0.0 {
                let rc = col_slice(r, i);
                axpy(&mut xc[..i], -t, &rc[..i]);
            }
        }
    }
    x
}
/// solve X R = B for an upper triangular R (n x n), B with n columns (`solve<OnTheRight>`)
pub fn upper_solve_right(r: &M, b: &M) -> M {
    let mut x = b.clone();
    let m = x.nrows();
    upper_solve_right_in_place(r, x.as_mut_slice(), m);
    x
}
/// the same in place, on a matrix of m rows stored column by column
pub fn upper_solve_right_in_place(r: &M, x: &mut [Real], m: usize) {
    let n = r.nrows();
    for j in 0..n {
        // x(:, j) = (b(:, j) - sum_{k<j} x(:, k) r(k, j)) / r(j, j)
        let (head, tail) = x.split_at_mut(j * m);
        let xj = &mut tail[..m];
        for k in 0..j {
            let rkj = r[(k, j)];
            if rkj != 0.0 {
                axpy(xj, -rkj, &head[k * m..(k + 1) * m]);
            }
        }
        let d = r[(j, j)];
        for v in xj.iter_mut() {
            *v /= d;
        }
    }
}

/// `A.ldlt()` of Eigen: L D L' of a symmetric matrix (its lower triangle is read) with the diagonal pivoting Eigen
/// does: at step k the largest remaining diagonal entry *as it stands before the update of that step* is taken.
pub struct Ldlt {
    n: usize,
    mat: Vec<Real>, // column-major: unit lower factor below the diagonal, D on it
    tr: Vec<usize>,
}
/// the factorization of `Ldlt` in place on a column-major n x n slice; `tr`: the transpositions, `temp`: n scratch
fn ldlt_factor(n: usize, mat: &mut [Real], tr: &mut [usize], temp: &mut [Real]) {
    for (j, t) in tr.iter_mut().enumerate() {
        *t = j;
    }
    let ix = |i: usize, j: usize| j * n + i;
    if n <= 1 {
        return;
    }
    for k in 0..n {
        // the largest diagonal entry of the corner
        let mut big = k;
        let mut bv = mat[ix(k, k)].abs();
        for i in k + 1..n {
            let v = mat[ix(i, i)].abs();
            if v > bv {
                bv = v;
                big = i;
            }
        }
        tr[k] = big;
        if k != big {
            // the transposition, on the lower triangle only
            for j in 0..k {
                mat.swap(ix(k, j), ix(big, j));
            }
            for i in big + 1..n {
                mat.swap(ix(i, k), ix(i, big));
            }
            mat.swap(ix(k, k), ix(big, big));
            for i in k + 1..big {
                mat.swap(ix(i, k), ix(big, i));
            }
        }
        let rs = n - k - 1;
        if k > 0 {
            let mut s = 0.0;
            for j in 0..k {
                temp[j] = mat[ix(j, j)] * mat[ix(k, j)];
                s += mat[ix(k, j)] * temp[j];
            }
            mat[ix(k, k)] -= s;
            if rs > 0 {
                // A21 -= A20 temp
                let (left, right) = mat.split_at_mut(k * n);
                let a21 = &mut right[k + 1..n];
                // (four columns in one pass over a21 where none of the four factors is zero: the same operations on
                //  every entry in the same order, one read and one write of a21 for four columns)
                let mut j = 0;
                while j < k {
                    if j + 4 <= k && temp[j] != 0.0 && temp[j + 1] != 0.0 && temp[j + 2] != 0.0 && temp[j + 3] != 0.0 {
                        let (n0, n1, n2, n3) = (-temp[j], -temp[j + 1], -temp[j + 2], -temp[j + 3]);
                        let c0 = &left[j * n + k + 1..(j + 1) * n];
                        let c1 = &left[(j + 1) * n + k + 1..(j + 2) * n];
                        let c2 = &left[(j + 2) * n + k + 1..(j + 3) * n];
                        let c3 = &left[(j + 3) * n + k + 1..(j + 4) * n];
                        let len = a21.len();
                        let (c0, c1, c2, c3) = (&c0[..len], &c1[..len], &c2[..len], &c3[..len]);
                        for i in 0..len {
                            a21[i] = (((a21[i] + n0 * c0[i]) + n1 * c1[i]) + n2 * c2[i]) + n3 * c3[i];
                        }
                        j += 4;
                        continue;
                    }
                    let t = temp[j];
                    if t != 0.0 {
                        axpy(a21, -t, &left[j * n + k + 1..(j + 1) * n]);
                    }
                    j += 1;
                }
            }
        }
        let akk = mat[ix(k, k)];
        let valid = akk.abs() > 0.0;
        if k == 0 && !valid {
            // the whole diagonal is zero: nothing more to do
            for (j, t) in tr.iter_mut().enumerate() {
                *t = j;
            }
            break;
        }
        if rs > 0 && valid {
            for x in &mut mat[k * n + k + 1..(k + 1) * n] {
                *x /= akk;
            }
        }
    }
}
/// the solve of `Ldlt` with a factorization made by `ldlt_factor`
fn ldlt_solve(n: usize, mat: &[Real], tr: &[usize], b: &mut [Real]) {
    let ix = |i: usize, j: usize| j * n + i;
    for k in 0..n {
        if tr[k] != k {
            b.swap(k, tr[k]);
        }
    }
    for i in 0..n {
        let t = b[i];
        if t != 0.0 {
            axpy(&mut b[i + 1..n], -t, &mat[ix(i + 1, i)..ix(n, i)]);
        }
    }
    for i in 0..n {
        let d = mat[ix(i, i)];
        if d.abs() > Real::MIN_POSITIVE {
            b[i] /= d;
        } else {
            b[i] = 0.0;
        }
    }
    for i in (0..n).rev() {
        b[i] -= dot(&mat[ix(i + 1, i)..ix(n, i)], &b[i + 1..n]);
    }
    for k in (0..n).rev() {
        if tr[k] != k {
            b.swap(k, tr[k]);
        }
    }
}
impl Ldlt {
    pub fn new(a: &M) -> Ldlt {
        let n = a.nrows();
        Self::from_vec(n, a.as_slice().to_vec())
    }
    pub fn new3(a: &M3) -> Ldlt {
        Self::from_vec(3, a.as_slice().to_vec())
    }
    fn from_vec(n: usize, mut mat: Vec<Real>) -> Ldlt {
        let mut tr: Vec<usize> = (0..n).collect();
        let mut temp = vec![0.0; n];
        ldlt_factor(n, &mut mat, &mut tr, &mut temp);
        Ldlt { n, mat, tr }
    }
    pub fn solve_slice(&self, b: &mut [Real]) {
        ldlt_solve(self.n, &self.mat, &self.tr, b);
    }
    pub fn solve_vec(&self, b: &V) -> V {
        let mut x = b.clone();
        self.solve_slice(x.as_mut_slice());
        x
    }
    pub fn solve(&self, b: &M) -> M {
        let mut x = b.clone();
        let n = self.n;
        for c in 0..b.ncols() {
            self.solve_slice(&mut x.as_mut_slice()[c * n..(c + 1) * n]);
        }
        x
    }
    pub fn solve3(&self, b: &V3) -> V3 {
        let mut x = [b[0], b[1], b[2]];
        self.solve_slice(&mut x);
        V3::new(x[0], x[1], x[2])
    }
    pub fn inverse3(&self) -> M3 {
        let mut r = M3::zeros();
        for c in 0..3 {
            let mut x = [0.0; 3];
            x[c] = 1.0;
            self.solve_slice(&mut x);
            for i in 0..3 {
                r[(i, c)] = x[i];
            }
        }
        r
    }
}

/// (single precision) `Ldlt` in double: the factorization and solve of the dense normal equations of the solve are
/// kept in double when `Real` is f32 (in single precision they fail along the weak directions of the window: the
/// latent directions next to frames with 1e7 times their information; README "Single precision"). Same arithmetic as
/// `ldlt_factor` / `ldlt_solve` (without the four-column pass), on a copy of the matrix in double.
#[cfg(feature = "f32")]
pub mod d64 {
    use crate::mat::{M, V};
    use crate::Real;
    fn factor(n: usize, mat: &mut [f64], tr: &mut [usize], temp: &mut [f64]) {
        for (j, t) in tr.iter_mut().enumerate() {
            *t = j;
        }
        let ix = |i: usize, j: usize| j * n + i;
        if n <= 1 {
            return;
        }
        for k in 0..n {
            let mut big = k;
            let mut bv = mat[ix(k, k)].abs();
            for i in k + 1..n {
                let v = mat[ix(i, i)].abs();
                if v > bv {
                    bv = v;
                    big = i;
                }
            }
            tr[k] = big;
            if k != big {
                for j in 0..k {
                    mat.swap(ix(k, j), ix(big, j));
                }
                for i in big + 1..n {
                    mat.swap(ix(i, k), ix(i, big));
                }
                mat.swap(ix(k, k), ix(big, big));
                for i in k + 1..big {
                    mat.swap(ix(i, k), ix(big, i));
                }
            }
            let rs = n - k - 1;
            if k > 0 {
                let mut s = 0.0;
                for j in 0..k {
                    temp[j] = mat[ix(j, j)] * mat[ix(k, j)];
                    s += mat[ix(k, j)] * temp[j];
                }
                mat[ix(k, k)] -= s;
                if rs > 0 {
                    let (left, right) = mat.split_at_mut(k * n);
                    let a21 = &mut right[k + 1..n];
                    for j in 0..k {
                        let t = temp[j];
                        if t != 0.0 {
                            let c = &left[j * n + k + 1..(j + 1) * n];
                            for (x, y) in a21.iter_mut().zip(c) {
                                *x -= t * y;
                            }
                        }
                    }
                }
            }
            let akk = mat[ix(k, k)];
            let valid = akk.abs() > 0.0;
            if k == 0 && !valid {
                for (j, t) in tr.iter_mut().enumerate() {
                    *t = j;
                }
                break;
            }
            if rs > 0 && valid {
                for x in &mut mat[k * n + k + 1..(k + 1) * n] {
                    *x /= akk;
                }
            }
        }
    }
    fn solve(n: usize, mat: &[f64], tr: &[usize], b: &mut [f64]) {
        let ix = |i: usize, j: usize| j * n + i;
        for k in 0..n {
            if tr[k] != k {
                b.swap(k, tr[k]);
            }
        }
        for i in 0..n {
            let t = b[i];
            if t != 0.0 {
                for (x, y) in b[i + 1..n].iter_mut().zip(&mat[ix(i + 1, i)..ix(n, i)]) {
                    *x -= t * y;
                }
            }
        }
        for i in 0..n {
            let d = mat[ix(i, i)];
            if d.abs() > f64::MIN_POSITIVE {
                b[i] /= d;
            } else {
                b[i] = 0.0;
            }
        }
        for i in (0..n).rev() {
            let s: f64 = mat[ix(i + 1, i)..ix(n, i)].iter().zip(&b[i + 1..n]).map(|(x, y)| x * y).sum();
            b[i] -= s;
        }
        for k in (0..n).rev() {
            if tr[k] != k {
                b.swap(k, tr[k]);
            }
        }
    }
    /// h x = b for every column of b, in double
    pub fn solve_dense(h: &M, b: &M) -> M {
        let n = h.nrows();
        let mut mat: Vec<f64> = h.as_slice().iter().map(|&x| x as f64).collect();
        let mut tr: Vec<usize> = (0..n).collect();
        let mut temp = vec![0.0; n];
        factor(n, &mut mat, &mut tr, &mut temp);
        let mut x = b.clone();
        let mut col = vec![0.0f64; n];
        for c in 0..b.ncols() {
            for i in 0..n {
                col[i] = b[(i, c)] as f64;
            }
            solve(n, &mat, &tr, &mut col);
            for i in 0..n {
                x[(i, c)] = col[i] as Real;
            }
        }
        x
    }
    /// h x = b with h (n x n, column-major) and b in double
    pub fn solve_dense64(n: usize, h: &[f64], b: &[f64]) -> Vec<f64> {
        let mut mat = h.to_vec();
        let mut tr: Vec<usize> = (0..n).collect();
        let mut temp = vec![0.0; n];
        factor(n, &mut mat, &mut tr, &mut temp);
        let mut x = b.to_vec();
        solve(n, &mat, &tr, &mut x);
        x
    }
    pub fn solve_dense_vec(h: &M, b: &V) -> V {
        let bm = M::from_column_slice(b.len(), 1, b.as_slice());
        V::from_column_slice(solve_dense(h, &bm).as_slice())
    }
}

/// `Ldlt` of a 3x3 matrix without allocation (the same arithmetic)
pub struct Ldlt3 {
    mat: [Real; 9],
    tr: [usize; 3],
}
impl Ldlt3 {
    pub fn new(a: &M3) -> Ldlt3 {
        let mut f = Ldlt3 { mat: [0.0; 9], tr: [0; 3] };
        f.mat.copy_from_slice(a.as_slice());
        let mut temp = [0.0; 3];
        ldlt_factor(3, &mut f.mat, &mut f.tr, &mut temp);
        f
    }
    pub fn solve3(&self, b: &V3) -> V3 {
        let mut x = [b[0], b[1], b[2]];
        ldlt_solve(3, &self.mat, &self.tr, &mut x);
        V3::new(x[0], x[1], x[2])
    }
    pub fn inverse3(&self) -> M3 {
        let mut r = M3::zeros();
        for c in 0..3 {
            let mut x = [0.0; 3];
            x[c] = 1.0;
            ldlt_solve(3, &self.mat, &self.tr, &mut x);
            for i in 0..3 {
                r[(i, c)] = x[i];
            }
        }
        r
    }
}

/// `FullPivLU<Matrix3d>` of Eigen: factorization with complete pivoting, the rank-aware solve and the estimate of the
/// reciprocal condition number (1-norm, Hager's method as in Eigen's ConditionEstimator.h).
pub struct FullPivLu3 {
    lu: M3,
    rt: [usize; 3], // row transpositions
    ct: [usize; 3], // column transpositions
    nonzero: usize,
    maxpivot: Real,
    l1: Real,
}
impl FullPivLu3 {
    pub fn new(a: &M3) -> Self {
        let mut lu = *a;
        let mut l1 = 0.0 as Real;
        for j in 0..3 {
            let s = lu[(0, j)].abs() + lu[(1, j)].abs() + lu[(2, j)].abs();
            if s > l1 {
                l1 = s;
            }
        }
        let (mut rt, mut ct) = ([0, 1, 2], [0, 1, 2]);
        let mut nonzero = 3;
        let mut maxpivot = 0.0 as Real;
        for k in 0..3 {
            // the biggest entry of the corner (first one in column order)
            let (mut bi, mut bj, mut bv) = (k, k, -1.0);
            for j in k..3 {
                for i in k..3 {
                    let v = lu[(i, j)].abs();
                    if v > bv {
                        bv = v;
                        bi = i;
                        bj = j;
                    }
                }
            }
            if bv == 0.0 {
                nonzero = k;
                for i in k..3 {
                    rt[i] = i;
                    ct[i] = i;
                }
                break;
            }
            if bv > maxpivot {
                maxpivot = bv;
            }
            rt[k] = bi;
            ct[k] = bj;
            if k != bi {
                lu.swap_rows(k, bi);
            }
            if k != bj {
                lu.swap_columns(k, bj);
            }
            if k < 2 {
                let p = lu[(k, k)];
                for i in k + 1..3 {
                    lu[(i, k)] /= p;
                }
                for j in k + 1..3 {
                    for i in k + 1..3 {
                        lu[(i, j)] -= lu[(i, k)] * lu[(k, j)];
                    }
                }
            }
        }
        FullPivLu3 { lu, rt, ct, nonzero, maxpivot, l1 }
    }
    fn rank(&self) -> usize {
        let thr = self.maxpivot.abs() * (Real::EPSILON * 3.0);
        (0..self.nonzero).filter(|&i| self.lu[(i, i)].abs() > thr).count()
    }
    pub fn solve(&self, rhs: &V3) -> V3 {
        let rank = self.rank();
        if rank == 0 {
            return V3::zeros();
        }
        // c = P rhs
        let mut c = *rhs;
        for k in 0..3 {
            if self.rt[k] != k {
                c.swap_rows(k, self.rt[k]);
            }
        }
        // L c = c (unit lower)
        for i in 0..3 {
            for j in 0..i {
                let t = self.lu[(i, j)] * c[j];
                c[i] -= t;
            }
        }
        // U c = c on the nonsingular part
        for i in (0..rank).rev() {
            for j in i + 1..rank {
                let t = self.lu[(i, j)] * c[j];
                c[i] -= t;
            }
            c[i] /= self.lu[(i, i)];
        }
        // result = Q c
        let q = Self::perm_cols(&self.ct);
        let mut dst = V3::zeros();
        for i in 0..rank {
            dst[q[i]] = c[i];
        }
        dst
    }
    /// the column permutation Q as an index map: identity with the column transpositions applied in order
    fn perm_cols(t: &[usize; 3]) -> [usize; 3] {
        let mut q = [0, 1, 2];
        for k in 0..3 {
            q.swap(k, t[k]);
        }
        q
    }
    fn solve_transposed(&self, rhs: &V3) -> V3 {
        let rank = self.rank();
        if rank == 0 {
            return V3::zeros();
        }
        // c = Q' rhs
        let q = Self::perm_cols(&self.ct);
        let mut c = V3::zeros();
        for i in 0..3 {
            c[i] = rhs[q[i]];
        }
        // U' c = c on the nonsingular part
        for i in 0..rank {
            for j in 0..i {
                let t = self.lu[(j, i)] * c[j];
                c[i] -= t;
            }
            c[i] /= self.lu[(i, i)];
        }
        // L' c = c
        for i in (0..3).rev() {
            for j in i + 1..3 {
                let t = self.lu[(j, i)] * c[j];
                c[i] -= t;
            }
        }
        // result = P' c
        for k in (0..3).rev() {
            if self.rt[k] != k {
                c.swap_rows(k, self.rt[k]);
            }
        }
        c
    }
    pub fn rcond(&self) -> Real {
        if self.l1 == 0.0 {
            return 0.0;
        }
        let inv = self.inv_l1_estimate();
        if inv == 0.0 {
            0.0
        } else {
            (1.0 / inv) / self.l1
        }
    }
    fn inv_l1_estimate(&self) -> Real {
        let n = 3usize;
        let l1 = |v: &V3| v[0].abs() + v[1].abs() + v[2].abs();
        let mut v = self.solve(&V3::new(1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0));
        let mut lower = l1(&v);
        let mut old_lower = lower;
        let mut sign = V3::zeros();
        let mut old_sign = V3::zeros();
        let mut have_old_sign = false;
        let mut vmax: isize = -1;
        let mut old_vmax: isize = vmax;
        for k in 0..4 {
            for i in 0..n {
                sign[i] = if v[i] < 0.0 { -1.0 } else { 1.0 };
            }
            if k > 0 && have_old_sign && sign == old_sign {
                break;
            }
            v = self.solve_transposed(&sign);
            let mut best = v[0].abs();
            vmax = 0;
            for i in 1..n {
                if v[i].abs() > best {
                    best = v[i].abs();
                    vmax = i as isize;
                }
            }
            if vmax == old_vmax {
                break;
            }
            let mut e = V3::zeros();
            e[vmax as usize] = 1.0;
            v = self.solve(&e);
            lower = l1(&v);
            if lower <= old_lower {
                break;
            }
            old_sign = sign;
            have_old_sign = true;
            old_vmax = vmax;
            old_lower = lower;
        }
        let mut alt = 1.0;
        for i in 0..n {
            v[i] = alt * (1.0 + (i as Real) / ((n - 1) as Real));
            alt = -alt;
        }
        v = self.solve(&v);
        let alternate = (2.0 * l1(&v)) / (3.0 * n as Real);
        lower.max(alternate)
    }
}

/// Symmetric eigen-decomposition with the eigenvalues in increasing order, as `SelfAdjointEigenSolver` returns them
/// (eigenvectors in the columns).
pub fn sym_eigen(a: &M) -> (V, M) {
    let n = a.nrows();
    if n == 0 {
        return (V::zeros(0), M::zeros(0, 0));
    }
    if n == 1 {
        return (V::from_element(1, a[(0, 0)]), M::identity(1, 1));
    }
    #[cfg(not(feature = "f32"))]
    let es = nalgebra::SymmetricEigen::new(a.clone());
    // (single precision: the decomposition in double; nalgebra's in single precision returns NaN on some of the
    //  well-scaled 45 x 45 coupling matrices of the latent selection)
    #[cfg(feature = "f32")]
    let es = {
        let e = nalgebra::SymmetricEigen::new(a.map(|x| x as f64));
        nalgebra::SymmetricEigen { eigenvalues: e.eigenvalues.map(|x| x as Real), eigenvectors: e.eigenvectors.map(|x| x as Real) }
    };
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&i, &j| es.eigenvalues[i].partial_cmp(&es.eigenvalues[j]).unwrap_or(std::cmp::Ordering::Equal));
    let mut ev = V::zeros(n);
    let mut vec = M::zeros(n, n);
    for (k, &i) in idx.iter().enumerate() {
        ev[k] = es.eigenvalues[i];
        vec.column_mut(k).copy_from(&es.eigenvectors.column(i));
    }
    (ev, vec)
}

#[cfg(test)]
mod tests {
    use super::*;
    fn rnd(m: usize, n: usize, seed: u64) -> M {
        let mut s = seed;
        M::from_fn(m, n, |_, _| {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((s >> 11) as Real) / ((1u64 << 53) as Real) - 0.5
        })
    }
    #[test]
    fn qr_keeps_the_gram_matrix() {
        let s = rnd(9, 5, 1);
        let r = tri_qr(&s);
        assert!((r.transpose() * &r - s.transpose() * &s).norm() < crate::tol(1e-13));
        for j in 0..5 {
            for i in j + 1..9 {
                assert_eq!(r[(i, j)], 0.0);
            }
        }
        let mut t = s.clone();
        let piv = partial_qr(&mut t, 2, crate::prec!(1e-11, 1e-5));
        assert_eq!(piv, 2);
        assert!((t.transpose() * &t - s.transpose() * &s).norm() < crate::tol(1e-13));
    }
    /// the reflections that skip the zero blocks of a reflector give the numbers of the plain loops, bit for bit:
    /// a stack as `cal_walk` makes it (a triangular block with columns of zeros in front, dense rows under it)
    #[test]
    fn sparse_reflectors_same_bits() {
        // the plain loops (what `tri_qr_in_place` and `partial_qr` were before the blocks)
        fn tri_plain(r: &mut M) {
            let (m, n) = r.shape();
            let data = r.as_mut_slice();
            let mut ess = vec![0.0; m];
            for k in 0..m.min(n) {
                let c0 = data[k * m + k];
                let tail_sq = sq_norm(&data[k * m + k + 1..(k + 1) * m]);
                if tail_sq <= Real::MIN_POSITIVE {
                    for x in &mut data[k * m + k + 1..(k + 1) * m] {
                        *x = 0.0;
                    }
                    continue;
                }
                let mut beta = (c0 * c0 + tail_sq).sqrt();
                if c0 >= 0.0 {
                    beta = -beta;
                }
                let len = m - k - 1;
                let e = &mut ess[..len];
                let den = c0 - beta;
                for (ei, x) in e.iter_mut().zip(&data[k * m + k + 1..(k + 1) * m]) {
                    *ei = x / den;
                }
                let tau = (beta - c0) / beta;
                data[k * m + k] = beta;
                for x in &mut data[k * m + k + 1..(k + 1) * m] {
                    *x = 0.0;
                }
                for j in k + 1..n {
                    let cj = &mut data[j * m + k..(j + 1) * m];
                    let tmp = dot(e, &cj[1..]) + cj[0];
                    cj[0] -= tau * tmp;
                    axpy(&mut cj[1..], -tau * tmp, e);
                }
            }
        }
        fn partial_plain(t: &mut M, np: usize, tol: Real) -> usize {
            let (m, n) = t.shape();
            let data = t.as_mut_slice();
            let scale = amax_slice(&data[..np.min(n) * m]);
            let mut piv = 0;
            let mut v = vec![0.0; m];
            for c in 0..np {
                if piv >= m {
                    break;
                }
                let len = m - piv;
                let nrm = sq_norm(&data[c * m + piv..(c + 1) * m]).sqrt();
                if !(nrm > tol * scale) || nrm == 0.0 {
                    for x in &mut data[c * m + piv..(c + 1) * m] {
                        *x = 0.0;
                    }
                    continue;
                }
                if len > 1 {
                    let v = &mut v[..len];
                    v.copy_from_slice(&data[c * m + piv..(c + 1) * m]);
                    let alpha = if v[0] > 0.0 { -nrm } else { nrm };
                    v[0] -= alpha;
                    let vn2 = sq_norm(v);
                    if vn2 > 0.0 {
                        let k = 2.0 / vn2;
                        for j in c..n {
                            let cj = &mut data[j * m + piv..(j + 1) * m];
                            let w = k * dot(v, cj);
                            axpy(cj, -w, v);
                        }
                    }
                    data[c * m + piv] = alpha;
                    for x in &mut data[c * m + piv + 1..(c + 1) * m] {
                        *x = 0.0;
                    }
                }
                piv += 1;
            }
            piv
        }
        // (the sign of a zero is not compared: a skipped entry keeps the sign it had)
        let same = |a: &M, b: &M| a.iter().zip(b.iter()).all(|(x, y)| x.to_bits() == y.to_bits() || (*x == 0.0 && *y == 0.0));
        for &(k, nc) in &[(70usize, 6usize), (133, 12), (260, 30)] {
            let top = blk(&tri_qr(&rnd(k + 5, k, (k + nc) as u64)), 0, 0, k, k);
            let rhs = rnd(k, 1, 77);
            let wk = rnd(nc, nc, 78);
            // columns [c | c' | rest | rhs]
            let mut s = M::zeros(k + nc, k + nc + 1);
            set_blk_from(&mut s, 0, 0, &top, 0, 0, k, nc);
            set_blk_from(&mut s, 0, 2 * nc, &top, 0, nc, k, k - nc);
            set_blk(&mut s, 0, k + nc, &rhs);
            for j in 0..nc {
                for i in 0..nc {
                    s[(k + i, j)] = -wk[(i, j)];
                    s[(k + i, nc + j)] = wk[(i, j)];
                }
            }
            let (mut a, mut b) = (s.clone(), s.clone());
            let (pa, pb) = (partial_qr(&mut a, nc, crate::prec!(1e-11, 1e-5)), partial_plain(&mut b, nc, crate::prec!(1e-11, 1e-5)));
            assert_eq!(pa, pb);
            assert!(same(&a, &b), "partial_qr {} {}", k, nc);
            let (mut ra, mut rb) = (blk(&a, pa, nc, k + nc - pa, k + 1), blk(&b, pb, nc, k + nc - pb, k + 1));
            tri_qr_in_place(&mut ra);
            tri_plain(&mut rb);
            assert!(same(&ra, &rb), "tri_qr {} {}", k, nc);
        }
        // a dense matrix goes the plain way
        let d = rnd(90, 60, 5);
        let (mut a, mut b) = (d.clone(), d.clone());
        tri_qr_in_place(&mut a);
        tri_plain(&mut b);
        assert!(same(&a, &b));
        let x: Vec<Real> = (0..100).map(|i| if (32..80).contains(&i) { 0.0 } else { 0.5 + i as Real }).collect();
        let y: Vec<Real> = (0..100).map(|i| 1.0 / (1.0 + i as Real)).collect();
        let mut nzb = Vec::new();
        nz_blocks16(&x, &mut nzb);
        assert_eq!(nzb, vec![0, 16, 80]);
        assert_eq!(dot_blk(&x, &y, &nzb).to_bits(), dot(&x, &y).to_bits());
    }
    #[test]
    fn ldlt_solves() {
        let b = rnd(7, 7, 3);
        let a = &b * b.transpose() + M::identity(7, 7) * 0.1;
        let x = rnd(7, 2, 5);
        let y = Ldlt::new(&a).solve(&(&a * &x));
        assert!((y - x).norm() < crate::tol(1e-11));
        let l = llt_lower(&a);
        assert!((&l * l.transpose() - &a).norm() < crate::tol(1e-13));
        assert!((lower_inverse(&l) * &l - M::identity(7, 7)).norm() < crate::tol(1e-12));
    }
    #[test]
    fn lu3() {
        let a = M3::new(2.0, 1.0, 0.5, -1.0, 3.0, 0.2, 0.3, 0.1, 4.0);
        let lu = FullPivLu3::new(&a);
        let b = V3::new(1.0, 2.0, 3.0);
        assert!((a * lu.solve(&b) - b).norm() < crate::tol(1e-14));
        assert!((a.transpose() * lu.solve_transposed(&b) - b).norm() < crate::tol(1e-14));
        let inv = a.try_inverse().unwrap();
        let n1 = |m: &M3| (0..3).map(|j| m.column(j).iter().map(|x| x.abs()).sum::<Real>()).fold(0.0, Real::max);
        let exact = 1.0 / (n1(&a) * n1(&inv));
        assert!((lu.rcond() - exact).abs() < 0.3 * exact);
    }
    #[test]
    fn triangular_solves() {
        let mut r = rnd(6, 6, 9);
        for j in 0..6 {
            for i in j + 1..6 {
                r[(i, j)] = 0.0;
            }
            r[(j, j)] += 2.0;
        }
        let b = rnd(6, 3, 11);
        assert!((&r * upper_solve(&r, &b) - &b).norm() < crate::tol(1e-13));
        let c = rnd(4, 6, 12);
        assert!((upper_solve_right(&r, &c) * &r - &c).norm() < crate::tol(1e-13));
    }
}
