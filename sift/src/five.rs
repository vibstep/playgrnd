//! The essential matrices through five matches: the minimal problem of two calibrated views, which the reference
//! tracker's consensus sampled (OpenCV's `findEssentialMat`). Against a linear solution through eight matches it
//! needs fewer clean matches per sample and, more important for images of streets, it has no trouble when the
//! matched points lie on one plane (a facade, the ground), where the linear solution is not determined.
//!
//! The method is the usual one: the matrices satisfying the five epipolar equations are x X + y Y + z Z + W, with
//! X, Y, Z, W a basis of the null space of the 5 x 9 system; that such a matrix be essential (zero determinant,
//! 2 E E' E = trace(E E') E) gives ten cubic equations in x, y, z; eliminated on the ten cubic monomials they give
//! the matrix of the multiplication by x on the remaining monomials x^2, xy, xz, y^2, yz, z^2, x, y, z, 1, whose real
//! eigenvalues and eigenvectors are the solutions (at most ten).
use nalgebra::{SMatrix, Schur};

pub(crate) type M3 = [[f64; 3]; 3];

/// polynomials in x, y, z of degree up to 1, 2, 3, on the monomials
///   1: x, y, z, 1
///   2: x^2, xy, xz, y^2, yz, z^2, x, y, z, 1
///   3: x^3, x^2 y, x^2 z, x y^2, xyz, x z^2, y^3, y^2 z, y z^2, z^3, then those of 2
type P1 = [f64; 4];
type P2 = [f64; 10];
type P3 = [f64; 20];

/// the monomial of 2 that is the product of two of 1
const T11: [[usize; 4]; 4] = [[0, 1, 2, 6], [1, 3, 4, 7], [2, 4, 5, 8], [6, 7, 8, 9]];
/// the monomial of 3 that is the product of one of 2 and one of 1
const T21: [[usize; 4]; 10] = [
    [0, 1, 2, 10],
    [1, 3, 4, 11],
    [2, 4, 5, 12],
    [3, 6, 7, 13],
    [4, 7, 8, 14],
    [5, 8, 9, 15],
    [10, 11, 12, 16],
    [11, 13, 14, 17],
    [12, 14, 15, 18],
    [16, 17, 18, 19],
];

#[inline]
fn mul11(a: &P1, b: &P1) -> P2 {
    let mut c = [0.0; 10];
    for i in 0..4 {
        for j in 0..4 {
            c[T11[i][j]] += a[i] * b[j];
        }
    }
    c
}

#[inline]
fn mul21(a: &P2, b: &P1) -> P3 {
    let mut c = [0.0; 20];
    for i in 0..10 {
        for j in 0..4 {
            c[T21[i][j]] += a[i] * b[j];
        }
    }
    c
}

#[inline]
fn sub2(a: &P2, b: &P2) -> P2 {
    let mut c = [0.0; 10];
    for i in 0..10 {
        c[i] = a[i] - b[i];
    }
    c
}

/// a vector of the null space of the n x n matrix `m` (row-major, n <= 10) taken as of rank n - 1: elimination with
/// full pivoting, the column left over is the free one
fn null_vector(m: &mut [[f64; 10]; 10], n: usize) -> Option<[f64; 10]> {
    let mut colp = [0usize, 1, 2, 3, 4, 5, 6, 7, 8, 9];
    for r in 0..n - 1 {
        let (mut br, mut bc, mut bv) = (r, r, 0.0f64);
        for i in r..n {
            for j in r..n {
                if m[i][colp[j]].abs() > bv {
                    bv = m[i][colp[j]].abs();
                    br = i;
                    bc = j;
                }
            }
        }
        if !(bv > 1e-13) {
            return None;
        }
        m.swap(r, br);
        colp.swap(r, bc);
        let pc = colp[r];
        let pv = m[r][pc];
        for j in 0..n {
            m[r][j] /= pv;
        }
        for i in 0..n {
            if i != r {
                let f = m[i][pc];
                if f != 0.0 {
                    for j in 0..n {
                        m[i][j] -= f * m[r][j];
                    }
                }
            }
        }
    }
    let free = colp[n - 1];
    let mut v = [0.0; 10];
    v[free] = 1.0;
    for r in 0..n - 1 {
        v[colp[r]] = -m[r][free];
    }
    Some(v)
}

/// The essential matrices e with x2' e x1 = 0 for the five matches `idx` of p1 (first image) and p2 (second), in
/// normalized image coordinates: written to `out`, their number returned (0 to 10). Not scaled.
pub(crate) fn five_point(p1: &[[f64; 2]], p2: &[[f64; 2]], idx: &[usize; 5], out: &mut [M3; 10]) -> usize {
    // the null space of the five equations: elimination with full pivoting, then orthonormal
    let mut m = [[0.0f64; 9]; 5];
    for (i, k) in idx.iter().enumerate() {
        let (a, b) = (p1[*k], p2[*k]);
        m[i] = [b[0] * a[0], b[0] * a[1], b[0], b[1] * a[0], b[1] * a[1], b[1], a[0], a[1], 1.0];
    }
    let mut colp = [0usize, 1, 2, 3, 4, 5, 6, 7, 8];
    for r in 0..5 {
        let (mut br, mut bc, mut bv) = (r, r, 0.0f64);
        for i in r..5 {
            for j in r..9 {
                if m[i][colp[j]].abs() > bv {
                    bv = m[i][colp[j]].abs();
                    br = i;
                    bc = j;
                }
            }
        }
        if !(bv > 1e-12) {
            return 0;
        }
        m.swap(r, br);
        colp.swap(r, bc);
        let pc = colp[r];
        let pv = m[r][pc];
        for j in 0..9 {
            m[r][j] /= pv;
        }
        for i in 0..5 {
            if i != r {
                let f = m[i][pc];
                if f != 0.0 {
                    for j in 0..9 {
                        m[i][j] -= f * m[r][j];
                    }
                }
            }
        }
    }
    let mut nv = [[0.0f64; 9]; 4];
    for n in 0..4 {
        let f = colp[5 + n];
        nv[n][f] = 1.0;
        for r in 0..5 {
            nv[n][colp[r]] = -m[r][f];
        }
    }
    for n in 0..4 {
        for p in 0..n {
            let d: f64 = (0..9).map(|i| nv[n][i] * nv[p][i]).sum();
            for i in 0..9 {
                nv[n][i] -= d * nv[p][i];
            }
        }
        let nrm = (0..9).map(|i| nv[n][i] * nv[n][i]).sum::<f64>().sqrt();
        if !(nrm > 1e-12) {
            return 0;
        }
        for i in 0..9 {
            nv[n][i] /= nrm;
        }
    }
    // the entries of E = x X + y Y + z Z + W as polynomials
    let e = |i: usize, j: usize| -> P1 { [nv[0][3 * i + j], nv[1][3 * i + j], nv[2][3 * i + j], nv[3][3 * i + j]] };
    let mut c = [[0.0f64; 20]; 10];
    // determinant
    {
        let m0 = sub2(&mul11(&e(1, 1), &e(2, 2)), &mul11(&e(1, 2), &e(2, 1)));
        let m1 = sub2(&mul11(&e(1, 0), &e(2, 2)), &mul11(&e(1, 2), &e(2, 0)));
        let m2 = sub2(&mul11(&e(1, 0), &e(2, 1)), &mul11(&e(1, 1), &e(2, 0)));
        let (a, b, d) = (mul21(&m0, &e(0, 0)), mul21(&m1, &e(0, 1)), mul21(&m2, &e(0, 2)));
        for k in 0..20 {
            c[0][k] = a[k] - b[k] + d[k];
        }
    }
    // (E E' - trace(E E') / 2) E
    let mut eet = [[[0.0f64; 10]; 3]; 3];
    for i in 0..3 {
        for j in i..3 {
            let mut s = [0.0; 10];
            for k in 0..3 {
                let p = mul11(&e(i, k), &e(j, k));
                for q in 0..10 {
                    s[q] += p[q];
                }
            }
            eet[i][j] = s;
            eet[j][i] = s;
        }
    }
    let mut half = [0.0f64; 10];
    for q in 0..10 {
        half[q] = 0.5 * (eet[0][0][q] + eet[1][1][q] + eet[2][2][q]);
    }
    for i in 0..3 {
        eet[i][i] = sub2(&eet[i][i], &half);
    }
    for i in 0..3 {
        for j in 0..3 {
            let row = &mut c[1 + 3 * i + j];
            for k in 0..3 {
                let p = mul21(&eet[i][k], &e(k, j));
                for q in 0..20 {
                    row[q] += p[q];
                }
            }
        }
    }
    // the ten cubic monomials eliminated (rows scaled first: the equations are of very different size)
    for r in 0..10 {
        let s = c[r].iter().fold(0.0f64, |a, b| a.max(b.abs()));
        if !(s > 0.0) || !s.is_finite() {
            return 0;
        }
        for q in 0..20 {
            c[r][q] /= s;
        }
    }
    for r in 0..10 {
        let mut br = r;
        for i in r + 1..10 {
            if c[i][r].abs() > c[br][r].abs() {
                br = i;
            }
        }
        if !(c[br][r].abs() > 1e-11) {
            return 0;
        }
        c.swap(r, br);
        let pv = c[r][r];
        for q in r..20 {
            c[r][q] /= pv;
        }
        for i in 0..10 {
            if i != r {
                let f = c[i][r];
                if f != 0.0 {
                    for q in r..20 {
                        c[i][q] -= f * c[r][q];
                    }
                }
            }
        }
    }
    // multiplication by x on the monomials b = x^2, xy, xz, y^2, yz, z^2, x, y, z, 1: x b = A b
    let mut at = [[0.0f64; 10]; 10];
    for i in 0..6 {
        for j in 0..10 {
            at[i][j] = -c[i][10 + j];
        }
    }
    at[6][0] = 1.0;
    at[7][1] = 1.0;
    at[8][2] = 1.0;
    at[9][6] = 1.0;
    if at.iter().flatten().any(|v| !v.is_finite()) {
        return 0;
    }
    let am = SMatrix::<f64, 10, 10>::from_fn(|i, j| at[i][j]);
    let Some(schur) = Schur::try_new(am, f64::EPSILON, 300) else { return 0 };
    let ev = schur.complex_eigenvalues();
    let mut n = 0;
    for l in ev.iter() {
        if !(l.im.abs() <= 1e-10 * (1.0 + l.re.abs())) || !l.re.is_finite() {
            continue;
        }
        let mut s = at;
        for i in 0..10 {
            s[i][i] -= l.re;
        }
        let Some(v) = null_vector(&mut s, 10) else { continue };
        if !(v[9].abs() > 1e-12 * v.iter().fold(0.0f64, |a, b| a.max(b.abs()))) {
            continue;
        }
        let (x, y, z) = (v[6] / v[9], v[7] / v[9], v[8] / v[9]);
        if !(x.is_finite() && y.is_finite() && z.is_finite()) {
            continue;
        }
        let mut em = [[0.0f64; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                let k = 3 * i + j;
                em[i][j] = x * nv[0][k] + y * nv[1][k] + z * nv[2][k] + nv[3][k];
            }
        }
        out[n] = em;
        n += 1;
        if n == 10 {
            break;
        }
    }
    n
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mul3(a: &M3, b: &M3) -> M3 {
        let mut c = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                c[i][j] = (0..3).map(|k| a[i][k] * b[k][j]).sum();
            }
        }
        c
    }

    /// n points seen by two cameras (the second at rotation r and translation t), on a plane when `plane`; and the
    /// true matrix [t]x r
    fn scene(n: usize, plane: bool, seed: u64) -> (Vec<[f64; 2]>, Vec<[f64; 2]>, M3) {
        let mut s = seed;
        let mut r = move || {
            s = s.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
            ((s >> 11) as f64) / ((1u64 << 53) as f64)
        };
        let (ay, ax) = (0.2f64, -0.07f64);
        let ry: M3 = [[ay.cos(), 0.0, ay.sin()], [0.0, 1.0, 0.0], [-ay.sin(), 0.0, ay.cos()]];
        let rx: M3 = [[1.0, 0.0, 0.0], [0.0, ax.cos(), -ax.sin()], [0.0, ax.sin(), ax.cos()]];
        let rot = mul3(&ry, &rx);
        let t = [0.5, -0.1, 0.2];
        let tx: M3 = [[0.0, -t[2], t[1]], [t[2], 0.0, -t[0]], [-t[1], t[0], 0.0]];
        let (mut p1, mut p2) = (Vec::new(), Vec::new());
        for _ in 0..n {
            let (u, v) = (4.0 * r() - 2.0, 3.0 * r() - 1.5);
            let x = [u, v, if plane { 5.0 + 0.4 * u - 0.2 * v } else { 2.0 + 6.0 * r() }];
            let y: Vec<f64> = (0..3).map(|i| rot[i][0] * x[0] + rot[i][1] * x[1] + rot[i][2] * x[2] + t[i]).collect();
            p1.push([x[0] / x[2], x[1] / x[2]]);
            p2.push([y[0] / y[2], y[1] / y[2]]);
        }
        (p1, p2, mul3(&tx, &rot))
    }

    fn unit(e: &M3) -> [f64; 9] {
        let n = e.iter().flatten().map(|v| v * v).sum::<f64>().sqrt();
        let mut o = [0.0; 9];
        for i in 0..9 {
            o[i] = e[i / 3][i % 3] / n;
        }
        o
    }

    #[test]
    fn five_matches_give_the_geometry() {
        // in a general scene and on a plane: every solution passes through the five matches and is essential,
        // and one of them is the true matrix (so it also fits the matches not used)
        for (plane, seed) in [(false, 1u64), (false, 2), (true, 3), (true, 4)] {
            let (p1, p2, et) = scene(30, plane, seed);
            let mut out = [[[0.0; 3]; 3]; 10];
            let n = five_point(&p1, &p2, &[0, 1, 2, 3, 4], &mut out);
            assert!(n >= 1, "no solution (plane {})", plane);
            let tu = unit(&et);
            let mut best = f64::MAX;
            for e in &out[..n] {
                let eu = unit(e);
                let em: M3 = [[eu[0], eu[1], eu[2]], [eu[3], eu[4], eu[5]], [eu[6], eu[7], eu[8]]];
                for k in 0..5 {
                    let (a, b) = (p1[k], p2[k]);
                    let r = b[0] * (em[0][0] * a[0] + em[0][1] * a[1] + em[0][2]) + b[1] * (em[1][0] * a[0] + em[1][1] * a[1] + em[1][2]) + em[2][0] * a[0] + em[2][1] * a[1] + em[2][2];
                    assert!(r.abs() < 1e-8, "match {} off by {}", k, r);
                }
                let mut tr: M3 = [[0.0; 3]; 3];
                for i in 0..3 {
                    for j in 0..3 {
                        tr[i][j] = em[j][i];
                    }
                }
                let eet = mul3(&em, &tr);
                let h = (eet[0][0] + eet[1][1] + eet[2][2]) / 2.0;
                let l = mul3(&eet, &em);
                for i in 0..3 {
                    for j in 0..3 {
                        assert!((l[i][j] - h * em[i][j]).abs() < 1e-7, "not essential: {}", l[i][j] - h * em[i][j]);
                    }
                }
                let d = (0..9).map(|i| (eu[i] - tu[i]).abs()).fold(0.0, f64::max).min((0..9).map(|i| (eu[i] + tu[i]).abs()).fold(0.0, f64::max));
                best = best.min(d);
            }
            assert!(best < 1e-6, "the true matrix is not among the {} solutions (nearest {}, plane {})", n, best, plane);
        }
    }

    #[test]
    fn nothing_from_five_equal_matches() {
        let p = vec![[0.1, 0.2]; 5];
        let mut out = [[[0.0; 3]; 3]; 10];
        assert_eq!(five_point(&p, &p, &[0, 1, 2, 3, 4], &mut out), 0);
    }
}
