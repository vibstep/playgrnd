//! Matrix types (plain f64, nalgebra storage, column-major) and the block operations the estimator is written with.
use crate::Real;
use nalgebra::{DMatrix, DVector, Matrix3, SMatrix, SVector, Vector2, Vector3};

pub type M = DMatrix<Real>;
pub type V = DVector<Real>;
pub type V2 = Vector2<Real>;
pub type V3 = Vector3<Real>;
pub type M3 = Matrix3<Real>;
pub type M23 = SMatrix<Real, 2, 3>;
pub type M26 = SMatrix<Real, 2, 6>;
pub type M2x13 = SMatrix<Real, 2, 13>;
pub type M2x15 = SMatrix<Real, 2, 15>;
pub type V15 = SVector<Real, 15>;
pub type M15 = SMatrix<Real, 15, 15>;
pub type M15x30 = SMatrix<Real, 15, 30>;

/// a(r.., c..) = b
pub fn set_blk(a: &mut M, r: usize, c: usize, b: &M) {
    let (nr, nc) = b.shape();
    if nr == 0 || nc == 0 {
        return;
    }
    let ar = a.nrows();
    assert!(r + nr <= ar && c + nc <= a.ncols());
    let (asl, bsl) = (a.as_mut_slice(), b.as_slice());
    for j in 0..nc {
        asl[(c + j) * ar + r..(c + j) * ar + r + nr].copy_from_slice(&bsl[j * nr..(j + 1) * nr]);
    }
}
/// a(r.., c..) = b(br.., bc..) of size nr x nc
#[allow(clippy::too_many_arguments)]
pub fn set_blk_from(a: &mut M, r: usize, c: usize, b: &M, br: usize, bc: usize, nr: usize, nc: usize) {
    if nr == 0 || nc == 0 {
        return;
    }
    let (ar, brw) = (a.nrows(), b.nrows());
    assert!(r + nr <= ar && c + nc <= a.ncols() && br + nr <= brw && bc + nc <= b.ncols());
    let (asl, bsl) = (a.as_mut_slice(), b.as_slice());
    for j in 0..nc {
        asl[(c + j) * ar + r..(c + j) * ar + r + nr].copy_from_slice(&bsl[(bc + j) * brw + br..(bc + j) * brw + br + nr]);
    }
}
/// a(r.., c..) += b
pub fn add_blk(a: &mut M, r: usize, c: usize, b: &M) {
    let (nr, nc) = b.shape();
    if nr == 0 || nc == 0 {
        return;
    }
    let ar = a.nrows();
    assert!(r + nr <= ar && c + nc <= a.ncols());
    let (asl, bsl) = (a.as_mut_slice(), b.as_slice());
    for j in 0..nc {
        let d = &mut asl[(c + j) * ar + r..(c + j) * ar + r + nr];
        let s = &bsl[j * nr..(j + 1) * nr];
        for i in 0..nr {
            d[i] += s[i];
        }
    }
}
/// a(r.., c..) -= b
pub fn sub_blk(a: &mut M, r: usize, c: usize, b: &M) {
    let (nr, nc) = b.shape();
    if nr == 0 || nc == 0 {
        return;
    }
    let ar = a.nrows();
    assert!(r + nr <= ar && c + nc <= a.ncols());
    let (asl, bsl) = (a.as_mut_slice(), b.as_slice());
    for j in 0..nc {
        let d = &mut asl[(c + j) * ar + r..(c + j) * ar + r + nr];
        let s = &bsl[j * nr..(j + 1) * nr];
        for i in 0..nr {
            d[i] -= s[i];
        }
    }
}
/// a(r.., c..) = b for a statically sized b
pub fn set_s<const R: usize, const C: usize>(a: &mut M, r: usize, c: usize, b: &SMatrix<Real, R, C>) {
    for j in 0..C {
        for i in 0..R {
            a[(r + i, c + j)] = b[(i, j)];
        }
    }
}
/// a(r.., c..) += b for a statically sized b
pub fn add_s<const R: usize, const C: usize>(a: &mut M, r: usize, c: usize, b: &SMatrix<Real, R, C>) {
    for j in 0..C {
        for i in 0..R {
            a[(r + i, c + j)] += b[(i, j)];
        }
    }
}
/// copy of a(r.., c..) of size nr x nc
pub fn blk(a: &M, r: usize, c: usize, nr: usize, nc: usize) -> M {
    let mut b = M::zeros(nr, nc);
    set_blk_from(&mut b, 0, 0, a, r, c, nr, nc);
    b
}
/// copy of the columns c .. c+n
pub fn cols(a: &M, c: usize, n: usize) -> M {
    blk(a, 0, c, a.nrows(), n)
}
/// copy of column c as a vector
pub fn col(a: &M, c: usize) -> V {
    let m = a.nrows();
    V::from_column_slice(&a.as_slice()[c * m..(c + 1) * m])
}
/// column c of a column-major matrix as a slice
#[inline]
pub fn col_slice(a: &M, c: usize) -> &[Real] {
    let m = a.nrows();
    &a.as_slice()[c * m..(c + 1) * m]
}
/// column c removed (`removeCol` of brk.cpp)
pub fn remove_col(a: &mut M, c: usize) {
    let (m, n) = a.shape();
    let mut d: Vec<Real> = std::mem::replace(a, M::zeros(0, 0)).data.into();
    d.drain(c * m..(c + 1) * m);
    *a = M::from_vec(m, n - 1, d);
}
/// the n columns from c removed
pub fn remove_cols(a: &mut M, c: usize, n: usize) {
    if n == 0 {
        return;
    }
    let (m, nc) = a.shape();
    let mut d: Vec<Real> = std::mem::replace(a, M::zeros(0, 0)).data.into();
    d.drain(c * m..(c + n) * m);
    *a = M::from_vec(m, nc - n, d);
}
/// largest absolute value (`cwiseAbs().maxCoeff()`), 0 for an empty matrix
pub fn amax(a: &M) -> Real {
    amax_slice(a.as_slice())
}
pub fn amax_slice(s: &[Real]) -> Real {
    // (four running maxima, so that the compiler can use the vector registers; the result is the same)
    let mut m = [0.0 as Real; 4];
    let ch = s.chunks_exact(4);
    let rem = ch.remainder();
    for x in ch {
        for q in 0..4 {
            let y = x[q].abs();
            if y > m[q] {
                m[q] = y;
            }
        }
    }
    let mut r = 0.0 as Real;
    for q in 0..4 {
        if m[q] > r {
            r = m[q];
        }
    }
    for &x in rem {
        let y = x.abs();
        if y > r {
            r = y;
        }
    }
    r
}
/// SIMD=0 in the environment: the kernels that have a vector form with another rounding (`dot`) use the scalar one
pub fn simd() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| {
        let off = std::env::var("SIMD").map(|v| v.trim() == "0").unwrap_or(false);
        !off && std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma")
    })
}
/// Dot product. Vectors of 32 entries or more, with AVX2 and FMA: sixteen running sums and fused multiply-add
/// (`dot_fma`: another rounding than the scalar form, four times its speed on long vectors); otherwise `dot_scalar`.
#[inline]
pub fn dot(a: &[Real], b: &[Real]) -> Real {
    if a.len().min(b.len()) >= 32 && simd() {
        unsafe { dot_fma(a, b) }
    } else {
        dot_scalar(a, b)
    }
}
/// (safety: the caller has checked that the processor has AVX2 and FMA)
#[cfg(not(feature = "f32"))]
#[target_feature(enable = "avx2,fma")]
unsafe fn dot_fma(a: &[Real], b: &[Real]) -> Real {
    use std::arch::x86_64::*;
    let n = a.len().min(b.len());
    let (pa, pb) = (a.as_ptr(), b.as_ptr());
    let (mut s0, mut s1, mut s2, mut s3) = (_mm256_setzero_pd(), _mm256_setzero_pd(), _mm256_setzero_pd(), _mm256_setzero_pd());
    let mut i = 0;
    while i + 16 <= n {
        s0 = _mm256_fmadd_pd(_mm256_loadu_pd(pa.add(i)), _mm256_loadu_pd(pb.add(i)), s0);
        s1 = _mm256_fmadd_pd(_mm256_loadu_pd(pa.add(i + 4)), _mm256_loadu_pd(pb.add(i + 4)), s1);
        s2 = _mm256_fmadd_pd(_mm256_loadu_pd(pa.add(i + 8)), _mm256_loadu_pd(pb.add(i + 8)), s2);
        s3 = _mm256_fmadd_pd(_mm256_loadu_pd(pa.add(i + 12)), _mm256_loadu_pd(pb.add(i + 12)), s3);
        i += 16;
    }
    while i + 4 <= n {
        s0 = _mm256_fmadd_pd(_mm256_loadu_pd(pa.add(i)), _mm256_loadu_pd(pb.add(i)), s0);
        i += 4;
    }
    let s = _mm256_add_pd(_mm256_add_pd(s0, s1), _mm256_add_pd(s2, s3));
    let mut q = [0.0 as Real; 4];
    _mm256_storeu_pd(q.as_mut_ptr(), s);
    let mut t = (q[0] + q[1]) + (q[2] + q[3]);
    while i < n {
        t += *pa.add(i) * *pb.add(i);
        i += 1;
    }
    t
}
/// `dot_fma` in single precision: the same sixteen running sums in the same order (four lanes of 128 bits), which
/// the GPU's `dot_cpu` reproduces
/// (safety: the caller has checked that the processor has AVX2 and FMA)
#[cfg(feature = "f32")]
#[target_feature(enable = "avx2,fma")]
unsafe fn dot_fma(a: &[Real], b: &[Real]) -> Real {
    use std::arch::x86_64::*;
    let n = a.len().min(b.len());
    let (pa, pb) = (a.as_ptr(), b.as_ptr());
    let (mut s0, mut s1, mut s2, mut s3) = (_mm_setzero_ps(), _mm_setzero_ps(), _mm_setzero_ps(), _mm_setzero_ps());
    let mut i = 0;
    while i + 16 <= n {
        s0 = _mm_fmadd_ps(_mm_loadu_ps(pa.add(i)), _mm_loadu_ps(pb.add(i)), s0);
        s1 = _mm_fmadd_ps(_mm_loadu_ps(pa.add(i + 4)), _mm_loadu_ps(pb.add(i + 4)), s1);
        s2 = _mm_fmadd_ps(_mm_loadu_ps(pa.add(i + 8)), _mm_loadu_ps(pb.add(i + 8)), s2);
        s3 = _mm_fmadd_ps(_mm_loadu_ps(pa.add(i + 12)), _mm_loadu_ps(pb.add(i + 12)), s3);
        i += 16;
    }
    while i + 4 <= n {
        s0 = _mm_fmadd_ps(_mm_loadu_ps(pa.add(i)), _mm_loadu_ps(pb.add(i)), s0);
        i += 4;
    }
    let s = _mm_add_ps(_mm_add_ps(s0, s1), _mm_add_ps(s2, s3));
    let mut q = [0.0 as Real; 4];
    _mm_storeu_ps(q.as_mut_ptr(), s);
    let mut t = (q[0] + q[1]) + (q[2] + q[3]);
    while i < n {
        t += *pa.add(i) * *pb.add(i);
        i += 1;
    }
    t
}
/// The blocks of 16 entries of `v` that hold a nonzero entry, as their first indices (increasing), among the whole
/// blocks of 16 from the start of `v` (the entries behind the last whole block are not listed: `dot_blk` and
/// `axpy_blk` always take them).
pub fn nz_blocks16(v: &[Real], out: &mut Vec<usize>) {
    out.clear();
    let n16 = v.len() - v.len() % 16;
    let mut i = 0;
    while i < n16 {
        if v[i..i + 16].iter().any(|x| *x != 0.0) {
            out.push(i);
        }
        i += 16;
    }
}
/// `dot(a, b)` for an `a` that is zero outside the blocks `blk` (of `nz_blocks16(a)`) and the entries behind its last
/// whole block of 16: the same running sums as `dot` with the same terms in the same order, without the terms that
/// are products with a zero of `a` (such a term leaves its running sum as it is, `b` being finite): the same number
/// bit for bit. The work is that of the listed blocks.
#[inline]
pub fn dot_blk(a: &[Real], b: &[Real], blk: &[usize]) -> Real {
    let n = a.len().min(b.len());
    #[cfg(not(feature = "f32"))]
    {
        if n >= 32 && simd() {
            assert!(blk.last().map_or(true, |&i| i + 16 <= n));
            return unsafe { dot_fma_blk(a, b, blk) };
        }
    }
    let _ = (n, blk);
    dot(a, b)
}
/// (safety: the caller has checked that the processor has AVX2 and FMA, and that every block is inside both slices)
#[cfg(not(feature = "f32"))]
#[target_feature(enable = "avx2,fma")]
unsafe fn dot_fma_blk(a: &[Real], b: &[Real], blk: &[usize]) -> Real {
    use std::arch::x86_64::*;
    let n = a.len().min(b.len());
    let (pa, pb) = (a.as_ptr(), b.as_ptr());
    let (mut s0, mut s1, mut s2, mut s3) = (_mm256_setzero_pd(), _mm256_setzero_pd(), _mm256_setzero_pd(), _mm256_setzero_pd());
    for &i in blk {
        s0 = _mm256_fmadd_pd(_mm256_loadu_pd(pa.add(i)), _mm256_loadu_pd(pb.add(i)), s0);
        s1 = _mm256_fmadd_pd(_mm256_loadu_pd(pa.add(i + 4)), _mm256_loadu_pd(pb.add(i + 4)), s1);
        s2 = _mm256_fmadd_pd(_mm256_loadu_pd(pa.add(i + 8)), _mm256_loadu_pd(pb.add(i + 8)), s2);
        s3 = _mm256_fmadd_pd(_mm256_loadu_pd(pa.add(i + 12)), _mm256_loadu_pd(pb.add(i + 12)), s3);
    }
    // (behind the last whole block: as `dot_fma`)
    let mut i = n - n % 16;
    while i + 4 <= n {
        s0 = _mm256_fmadd_pd(_mm256_loadu_pd(pa.add(i)), _mm256_loadu_pd(pb.add(i)), s0);
        i += 4;
    }
    let s = _mm256_add_pd(_mm256_add_pd(s0, s1), _mm256_add_pd(s2, s3));
    let mut q = [0.0 as Real; 4];
    _mm256_storeu_pd(q.as_mut_ptr(), s);
    let mut t = (q[0] + q[1]) + (q[2] + q[3]);
    while i < n {
        t += *pa.add(i) * *pb.add(i);
        i += 1;
    }
    t
}
/// `axpy(y, a, x)` for an `x` that is zero outside the blocks `blk` (of `nz_blocks16(x)`) and the entries behind its
/// last whole block of 16: the entries of `y` at the zeros of `x` are left as they are (`axpy` adds a zero to them).
#[inline]
pub fn axpy_blk(y: &mut [Real], a: Real, x: &[Real], blk: &[usize]) {
    let n = y.len().min(x.len());
    for &i in blk {
        let (yb, xb) = (&mut y[i..i + 16], &x[i..i + 16]);
        for q in 0..16 {
            yb[q] += a * xb[q];
        }
    }
    let i0 = n - n % 16;
    for (yi, xi) in y[i0..n].iter_mut().zip(&x[i0..n]) {
        *yi += a * xi;
    }
}
/// dot product (four running sums, so that the compiler can use the vector registers)
#[inline]
pub fn dot_scalar(a: &[Real], b: &[Real]) -> Real {
    let n = a.len().min(b.len());
    let (a, b) = (&a[..n], &b[..n]);
    let mut s = [0.0 as Real; 4];
    let ca = a.chunks_exact(4);
    let cb = b.chunks_exact(4);
    let (ra, rb) = (ca.remainder(), cb.remainder());
    for (x, y) in ca.zip(cb) {
        s[0] += x[0] * y[0];
        s[1] += x[1] * y[1];
        s[2] += x[2] * y[2];
        s[3] += x[3] * y[3];
    }
    let mut t = (s[0] + s[1]) + (s[2] + s[3]);
    for (x, y) in ra.iter().zip(rb) {
        t += x * y;
    }
    t
}
/// y += a x
#[inline]
pub fn axpy(y: &mut [Real], a: Real, x: &[Real]) {
    for (yi, xi) in y.iter_mut().zip(x) {
        *yi += a * xi;
    }
}
/// sum of squares
#[inline]
pub fn sq_norm(a: &[Real]) -> Real {
    dot(a, a)
}
/// a statically sized matrix as a dynamic one
pub fn dynm<const R: usize, const C: usize>(b: &SMatrix<Real, R, C>) -> M {
    M::from_column_slice(R, C, b.as_slice())
}
pub fn v3(v: &V, i: usize) -> V3 {
    V3::new(v[i], v[i + 1], v[i + 2])
}
pub fn all_finite(v: &V) -> bool {
    v.iter().all(|x| x.is_finite())
}
