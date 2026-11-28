//! Dense kernels on column-major slices (a matrix is a slice and its leading dimension): matrix products through the
//! `matrixmultiply` crate (cache-blocked, AVX2/FMA kernels chosen at run time, one thread per call), the lower triangle
//! of a product A B' by blocks, and the Householder triangularizations of `qr.rs` in blocked form (same reflectors,
//! applied a panel at a time as I - V T V' with matrix products) and in the form that adds rows to a triangular factor.
//!
//! Everything here is deterministic for a given machine: a call does the same arithmetic whatever the number of
//! threads. The callers that run kernels in parallel split the work in fixed chunks, and so do the two kernels that
//! are parallel themselves (`qr_blocked_par`, `gram_upper`).
// the matrix product of the scalar type
#[cfg(not(feature = "f32"))]
use matrixmultiply::dgemm as mm_gemm;
#[cfg(feature = "f32")]
use matrixmultiply::sgemm as mm_gemm;
use crate::Real;
use crate::mat::{axpy, dot, sq_norm};
use rayon::prelude::*;

/// C (m x n) = alpha A (m x k) B (k x n) + beta C
#[allow(clippy::too_many_arguments)]
pub fn gemm(m: usize, k: usize, n: usize, alpha: Real, a: &[Real], lda: usize, b: &[Real], ldb: usize, beta: Real, c: &mut [Real], ldc: usize) {
    if m == 0 || n == 0 {
        return;
    }
    assert!(lda >= m.max(1) && ldb >= k.max(1) && ldc >= m);
    assert!(k == 0 || (a.len() >= lda * (k - 1) + m && b.len() >= ldb * (n - 1) + k));
    assert!(c.len() >= ldc * (n - 1) + m);
    unsafe { mm_gemm(m, k, n, alpha, a.as_ptr(), 1, lda as isize, b.as_ptr(), 1, ldb as isize, beta, c.as_mut_ptr(), 1, ldc as isize) }
}
/// C (m x n) = alpha A (m x k) B' + beta C, B being n x k
#[allow(clippy::too_many_arguments)]
pub fn gemm_nt(m: usize, k: usize, n: usize, alpha: Real, a: &[Real], lda: usize, b: &[Real], ldb: usize, beta: Real, c: &mut [Real], ldc: usize) {
    if m == 0 || n == 0 {
        return;
    }
    assert!(lda >= m.max(1) && ldb >= n.max(1) && ldc >= m);
    assert!(k == 0 || (a.len() >= lda * (k - 1) + m && b.len() >= ldb * (k - 1) + n));
    assert!(c.len() >= ldc * (n - 1) + m);
    unsafe { mm_gemm(m, k, n, alpha, a.as_ptr(), 1, lda as isize, b.as_ptr(), ldb as isize, 1, beta, c.as_mut_ptr(), 1, ldc as isize) }
}
/// C (m x n) = alpha A' B (k x n) + beta C, A being k x m
#[allow(clippy::too_many_arguments)]
pub fn gemm_tn(m: usize, k: usize, n: usize, alpha: Real, a: &[Real], lda: usize, b: &[Real], ldb: usize, beta: Real, c: &mut [Real], ldc: usize) {
    if m == 0 || n == 0 {
        return;
    }
    assert!(lda >= k.max(1) && ldb >= k.max(1) && ldc >= m);
    assert!(k == 0 || (a.len() >= lda * (m - 1) + k && b.len() >= ldb * (n - 1) + k));
    assert!(c.len() >= ldc * (n - 1) + m);
    unsafe { mm_gemm(m, k, n, alpha, a.as_ptr(), lda as isize, 1, b.as_ptr(), 1, ldb as isize, beta, c.as_mut_ptr(), 1, ldc as isize) }
}
/// y (m) += A (m x n) x
pub fn gemv_add(m: usize, n: usize, a: &[Real], lda: usize, x: &[Real], y: &mut [Real]) {
    for j in 0..n {
        if x[j] != 0.0 {
            axpy(&mut y[..m], x[j], &a[j * lda..j * lda + m]);
        }
    }
}
/// y (n) = A' x, A being m x n
pub fn gemv_t(m: usize, n: usize, a: &[Real], lda: usize, x: &[Real], y: &mut [Real]) {
    for j in 0..n {
        y[j] = dot(&a[j * lda..j * lda + m], &x[..m]);
    }
}

/// Rows i0..i1 of the lower triangle of A B' (A, B: n x k), by blocks: the entries (i, j) with j < the end of the
/// block of i are computed (so a little more than the triangle), into `c` (i1 - i0 rows, n columns, leading dimension
/// i1 - i0), which must be zero or hold what the product is added to. With B = A this is a symmetric rank update at
/// about half the cost of the full product.
pub fn lower_rows_nt(n: usize, k: usize, a: &[Real], lda: usize, b: &[Real], ldb: usize, i0: usize, i1: usize, c: &mut [Real]) {
    const BS: usize = 32;
    let ldc = i1 - i0;
    let mut r0 = i0;
    while r0 < i1 {
        let r1 = (r0 + BS).min(i1);
        // rows r0..r1, columns 0..r1
        if k > 0 {
            gemm_nt(r1 - r0, k, r1, 1.0, &a[r0..], lda, b, ldb, 1.0, &mut c[r0 - i0..], ldc);
        }
        r0 = r1;
    }
    let _ = n;
}

/// R'R for an upper triangular R (n x n, leading dimension n), full, into `h` (n x n): by blocks of rows that stop at
/// the diagonal (a third of the multiplications of the full product), in four fixed bands in parallel.
pub fn gram_upper(n: usize, r: &[Real], h: &mut [Real]) {
    const BS: usize = 32;
    // L = R' as a matrix of its own: row i of the lower triangle of L L' is L(i, 0..=i) L(0..=i, 0..=i)'
    let mut l = vec![0.0; n * n];
    for j in 0..n {
        for i in 0..=j {
            l[i * n + j] = r[j * n + i];
        }
    }
    let l = &l;
    let nb = if n >= 64 { 4 } else { 1 };
    // (the work of a row grows with its square)
    let edge = |b: usize| if b >= nb { n } else { (n as Real * (b as Real / nb as Real).cbrt()).round() as usize };
    let bands: Vec<Vec<Real>> = (0..nb)
        .into_par_iter()
        .map(|b| {
            let (i0, i1) = (edge(b), edge(b + 1));
            let ldc = i1 - i0;
            let mut c = vec![0.0; ldc * n];
            let mut r0 = i0;
            while r0 < i1 {
                let r1 = (r0 + BS).min(i1);
                gemm_nt(r1 - r0, r1, r1, 1.0, &l[r0..], n, l, n, 0.0, &mut c[r0 - i0..], ldc);
                r0 = r1;
            }
            c
        })
        .collect();
    for (b, c) in bands.iter().enumerate() {
        let (i0, i1) = (edge(b), edge(b + 1));
        for j in 0..i1 {
            for i in i0.max(j)..i1 {
                let v = c[j * (i1 - i0) + i - i0];
                h[j * n + i] = v;
                h[i * n + j] = v;
            }
        }
    }
}

/// One Householder reflection as Eigen's makeHouseholder (and `tri_qr_in_place`): for the vector x = [c0; tail] it
/// returns (tau, beta) and leaves the essential part in `tail`, with H = I - tau v v', v = [1; essential],
/// H x = [beta; 0]. tau = 0: no reflection (the tail is zero already).
#[inline]
fn make_householder(c0: Real, tail: &mut [Real]) -> (Real, Real) {
    let tail_sq = sq_norm(tail);
    if tail_sq <= Real::MIN_POSITIVE {
        for x in tail.iter_mut() {
            *x = 0.0;
        }
        return (0.0, c0);
    }
    let mut beta = (c0 * c0 + tail_sq).sqrt();
    if c0 >= 0.0 {
        beta = -beta;
    }
    let den = c0 - beta;
    for x in tail.iter_mut() {
        *x /= den;
    }
    ((beta - c0) / beta, beta)
}

/// Scratch of the blocked triangularization (kept by the caller across calls to avoid allocations).
#[derive(Default)]
pub struct QrWs {
    v: Vec<Real>,
    w: Vec<Real>,
}

/// Householder triangularization of the first `nf` columns of the m x n matrix `a` (leading dimension lda), applied
/// to all n columns: the same reflections as `tri_qr_in_place`, a panel of columns at a time, the columns behind the
/// panel updated with matrix products. Below the diagonal the factored columns are set to zero.
pub fn qr_blocked(a: &mut [Real], lda: usize, m: usize, n: usize, nf: usize, ws: &mut QrWs) {
    qr_blocked_impl(a, lda, m, n, nf, ws, false)
}
/// The same; the columns behind a panel are updated in four fixed parts, in parallel, when there are enough of them.
pub fn qr_blocked_par(a: &mut [Real], lda: usize, m: usize, n: usize, nf: usize, ws: &mut QrWs) {
    qr_blocked_impl(a, lda, m, n, nf, ws, true)
}
fn qr_blocked_impl(a: &mut [Real], lda: usize, m: usize, n: usize, nf: usize, ws: &mut QrWs, par: bool) {
    const NB: usize = 16;
    let nf = nf.min(m).min(n);
    let mut t = [0.0 as Real; NB * NB];
    let mut tau = [0.0 as Real; NB];
    let mut j0 = 0;
    while j0 < nf {
        let nb = NB.min(nf - j0);
        let j1 = j0 + nb;
        let n2 = n - j1;
        let mr = m - j0;
        // the products pay off when there is enough behind the panel
        let blocked = nb >= 4 && n2 >= 8 && mr * n2 >= 2048;
        let last = if blocked { j1 } else { n };
        for k in j0..j1 {
            let (head, rest) = a.split_at_mut(k * lda + k + 1);
            let c0 = head[k * lda + k];
            let (tk, beta) = make_householder(c0, &mut rest[..m - k - 1]);
            head[k * lda + k] = beta;
            tau[k - j0] = tk;
            if tk == 0.0 {
                continue;
            }
            // columns k+1 .. last: rest starts at (k+1, k); column j starts at rest[(j - k) * lda - 1]
            let (e, cols) = rest.split_at_mut((lda - 1).min(rest.len()));
            let e = &e[..m - k - 1];
            for j in k + 1..last {
                let cj = &mut cols[(j - k - 1) * lda..(j - k - 1) * lda + m - k];
                let tmp = dot(e, &cj[1..]) + cj[0];
                cj[0] -= tk * tmp;
                axpy(&mut cj[1..], -tk * tmp, e);
            }
        }
        if blocked {
            // V: the reflectors of the panel, mr x nb, unit lower trapezoidal
            ws.v.clear();
            ws.v.resize(mr * nb, 0.0);
            for i in 0..nb {
                let k = j0 + i;
                ws.v[i * mr + i] = 1.0;
                ws.v[i * mr + i + 1..(i + 1) * mr].copy_from_slice(&a[k * lda + k + 1..k * lda + m]);
            }
            // T (upper triangular): H_1 .. H_nb = I - V T V'
            for i in 0..nb {
                for r in 0..=i {
                    t[i * NB + r] = 0.0;
                }
                if tau[i] == 0.0 {
                    continue;
                }
                let vi = &ws.v[i * mr + i..(i + 1) * mr];
                for r in 0..i {
                    t[i * NB + r] = -tau[i] * dot(&ws.v[r * mr + i..(r + 1) * mr], vi);
                }
                for r in 0..i {
                    let mut s = 0.0;
                    for c in r..i {
                        s += t[c * NB + r] * t[i * NB + c];
                    }
                    t[i * NB + r] = s;
                }
                t[i * NB + i] = tau[i];
            }
            // A2 := (I - V T' V') A2, on the columns `a2` (nc of them) with the scratch `w`
            let (v, tt): (&[Real], &[Real; NB * NB]) = (&ws.v, &t);
            let update = |a2: &mut [Real], nc: usize, w: &mut Vec<Real>| {
                w.clear();
                w.resize(nb * nc, 0.0);
                gemm_tn(nb, mr, nc, 1.0, v, mr, a2, lda, 0.0, w, nb);
                for j in 0..nc {
                    let wj = &mut w[j * nb..(j + 1) * nb];
                    for r in (0..nb).rev() {
                        let mut s = 0.0;
                        for c in 0..=r {
                            s += tt[r * NB + c] * wj[c];
                        }
                        wj[r] = s;
                    }
                }
                gemm(mr, nb, nc, -1.0, v, mr, w, nb, 1.0, a2, lda);
            };
            let a2 = &mut a[j1 * lda + j0..];
            if par && n2 >= 48 && mr * n2 >= 1 << 14 {
                let cc = (n2 + 3) / 4;
                a2.par_chunks_mut(lda * cc).enumerate().for_each(|(i, ch)| {
                    if i * cc < n2 {
                        update(ch, cc.min(n2 - i * cc), &mut Vec::new());
                    }
                });
            } else {
                update(a2, n2, &mut ws.w);
            }
        }
        for k in j0..j1 {
            for x in &mut a[k * lda + k + 1..k * lda + m] {
                *x = 0.0;
            }
        }
        j0 = j1;
    }
}

/// Rows are added to a triangular factor: `r` is n x nc (leading dimension ldr), upper triangular in its first n
/// columns (nc >= n: the columns behind are right-hand sides), `p` holds np rows on the same nc columns (leading
/// dimension ldp). On return `r` is the triangular factor of [r; p] and `p` is zero in its first n columns (its other
/// columns hold what is left of the rows: the residual of the right-hand sides). The same reflections as the
/// triangularization of the stacked matrix: each one involves a diagonal entry of `r` and the column of `p` under it.
pub fn qr_add_rows(r: &mut [Real], ldr: usize, n: usize, nc: usize, p: &mut [Real], ldp: usize, np: usize) {
    if np == 0 {
        return;
    }
    for k in 0..n {
        let (pk, prest) = p[k * ldp..].split_at_mut(ldp);
        let e = &mut pk[..np];
        let (tk, beta) = make_householder(r[k * ldr + k], e);
        r[k * ldr + k] = beta;
        if tk == 0.0 {
            continue;
        }
        for j in k + 1..nc {
            let pj = &mut prest[(j - k - 1) * ldp..(j - k - 1) * ldp + np];
            let tmp = dot(e, pj) + r[j * ldr + k];
            r[j * ldr + k] -= tk * tmp;
            axpy(pj, -tk * tmp, e);
        }
        for x in e.iter_mut() {
            *x = 0.0;
        }
    }
}

/// true when the leading n x n part of `a` (leading dimension lda) is upper triangular
pub fn is_upper(a: &[Real], lda: usize, n: usize) -> bool {
    for j in 0..n {
        for x in &a[j * lda + j + 1..j * lda + n] {
            if *x != 0.0 {
                return false;
            }
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mat::*;
    use crate::qr::tri_qr;
    fn rnd(m: usize, n: usize, seed: u64) -> M {
        let mut s = seed;
        M::from_fn(m, n, |_, _| {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((s >> 11) as Real) / ((1u64 << 53) as Real) - 0.5
        })
    }
    #[test]
    fn products() {
        let (a, b, bt) = (rnd(7, 5, 1), rnd(5, 9, 2), rnd(9, 5, 3));
        let mut c = M::zeros(7, 9);
        gemm(7, 5, 9, 1.0, a.as_slice(), 7, b.as_slice(), 5, 0.0, c.as_mut_slice(), 7);
        assert!((&c - &a * &b).norm() < crate::tol(1e-13));
        gemm_nt(7, 5, 9, 1.0, a.as_slice(), 7, bt.as_slice(), 9, 0.0, c.as_mut_slice(), 7);
        assert!((&c - &a * bt.transpose()).norm() < crate::tol(1e-13));
        let at = rnd(5, 7, 4);
        gemm_tn(7, 5, 9, 1.0, at.as_slice(), 5, b.as_slice(), 5, 0.0, c.as_mut_slice(), 7);
        assert!((&c - at.transpose() * &b).norm() < crate::tol(1e-13));
        let z = rnd(70, 40, 5);
        let full = &z * z.transpose();
        let mut l = M::zeros(70, 70);
        lower_rows_nt(70, 40, z.as_slice(), 70, z.as_slice(), 70, 0, 70, l.as_mut_slice());
        for j in 0..70 {
            for i in j..70 {
                assert!((l[(i, j)] - full[(i, j)]).abs() < crate::tol(1e-12));
            }
        }
        let mut part = M::zeros(20, 70);
        lower_rows_nt(70, 40, z.as_slice(), 70, z.as_slice(), 70, 33, 53, part.as_mut_slice());
        for j in 0..70 {
            for i in 33..53 {
                if i >= j {
                    assert!((part[(i - 33, j)] - full[(i, j)]).abs() < crate::tol(1e-12));
                }
            }
        }
    }
    #[test]
    fn gram_of_a_triangle() {
        for &n in &[5usize, 70, 133] {
            let r = tri_qr(&rnd(n + 3, n, n as u64));
            let r = blk(&r, 0, 0, n, n);
            let mut h = M::zeros(n, n);
            gram_upper(n, r.as_slice(), h.as_mut_slice());
            let want = r.transpose() * &r;
            assert!((&h - &want).norm() < crate::tol(1e-12) * want.norm());
        }
    }
    #[test]
    fn blocked_qr_is_the_plain_one() {
        for &(m, n, nf) in &[(300usize, 60usize, 60usize), (90, 91, 90), (500, 46, 45), (40, 70, 40), (200, 80, 20), (5, 3, 3)] {
            let s = rnd(m, n, (m * n) as u64);
            let mut a = s.clone();
            qr_blocked(a.as_mut_slice(), m, m, n, nf, &mut QrWs::default());
            let mut ap = s.clone();
            qr_blocked_par(ap.as_mut_slice(), m, m, n, nf, &mut QrWs::default());
            assert!((&a - &ap).norm() < crate::tol(1e-12) * a.norm());
            if nf == m.min(n) {
                let r = tri_qr(&s);
                assert!((&a - &r).norm() < crate::tol(1e-11) * r.norm(), "{} {} {}", m, n, (&a - &r).norm());
            }
            assert!((a.transpose() * &a - s.transpose() * &s).norm() < crate::tol(1e-11) * (s.transpose() * &s).norm());
            for j in 0..nf {
                for i in j + 1..m {
                    assert_eq!(a[(i, j)], 0.0);
                }
            }
        }
    }
    #[test]
    fn added_rows() {
        let (n, np) = (30usize, 17usize);
        let mut top = tri_qr(&rnd(n + 3, n + 1, 7));
        top = blk(&top, 0, 0, n, n + 1);
        let rows = rnd(np, n + 1, 8);
        let mut st = M::zeros(n + np, n + 1);
        set_blk(&mut st, 0, 0, &top);
        set_blk(&mut st, n, 0, &rows);
        let want = tri_qr(&st);
        let (mut r, mut p) = (top.clone(), rows.clone());
        assert!(is_upper(r.as_slice(), n, n));
        qr_add_rows(r.as_mut_slice(), n, n, n + 1, p.as_mut_slice(), np, np);
        assert!((&r - blk(&want, 0, 0, n, n + 1)).norm() < crate::tol(1e-12));
        // what is left of the right-hand side has the norm of the last row of the stacked factor
        let res = p.column(n).norm();
        assert!((res - want[(n, n)].abs()).abs() < crate::tol(1e-12));
    }
}
