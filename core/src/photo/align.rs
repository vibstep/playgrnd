//! Patch templates and their alignment on intensity (photo.hpp: `Pattern`, `makeTemplate`, `linearizeAt`, `align`,
//! `sqrtInfo`), and the 2x2 symmetric eigen-decomposition as Eigen's `SelfAdjointEigenSolver<Matrix2d>` computes it
//! (same operations in the same order, so that the steps of the alignment are the C++'s).
use crate::Real;
use super::img::Img;
use crate::mat::V2;
use nalgebra::Matrix2;

pub type M2 = Matrix2<Real>;

/// square pattern of (2R+1)^2 offsets, row by row
#[derive(Clone, Debug)]
pub struct Pattern {
    pub r: i32,
    pub off: Vec<V2>,
}
impl Default for Pattern {
    fn default() -> Self {
        Pattern { r: 2, off: Vec::new() }
    }
}
impl Pattern {
    pub fn set(&mut self, r: i32) {
        self.r = r;
        self.off.clear();
        for y in -r..=r {
            for x in -r..=r {
                self.off.push(V2::new(x as Real, y as Real));
            }
        }
    }
}

/// level-0 pixel coordinate at pyramid level l, and back (pixel centres at integers)
#[inline]
pub fn lvl(x: Real, l: usize) -> Real {
    (x + 0.5) / (1u32 << l) as Real - 0.5
}
#[inline]
pub fn unlvl(x: Real, l: usize) -> Real {
    (x + 0.5) * (1u32 << l) as Real - 0.5
}

/// Template of a point at pixel u of the host pyramid, one per level (empty at a coarse level where the patch leaves
/// the image). None when it leaves the image at level 0.
pub fn make_template(py: &[Img], pat: &Pattern, u: &V2) -> Option<Vec<Vec<f32>>> {
    let mut t: Vec<Vec<f32>> = vec![Vec::new(); py.len()];
    for (l, im) in py.iter().enumerate() {
        let (x, y) = (lvl(u.x, l), lvl(u.y, l));
        let tl = &mut t[l];
        tl.reserve_exact(pat.off.len());
        for o in &pat.off {
            let (sx, sy) = (x + o.x, y + o.y);
            if !im.inside(sx, sy) {
                if l == 0 {
                    return None;
                }
                tl.clear();
                break;
            }
            tl.push(im.samp(sx, sy).0);
        }
    }
    Some(t)
}

/// (PHXBLUR) the level-0 patch of half width m around pixel u (integer offsets, (2m + 1)^2 samples, row by
/// row); None when it leaves the image
pub fn make_patch(im: &Img, u: &V2, m: i32) -> Option<Vec<f32>> {
    let mut t = Vec::with_capacity(((2 * m + 1) * (2 * m + 1)) as usize);
    for dy in -m..=m {
        for dx in -m..=m {
            let (sx, sy) = (u.x + dx as Real, u.y + dy as Real);
            if !im.inside(sx, sy) {
                return None;
            }
            t.push(im.samp(sx, sy).0);
        }
    }
    Some(t)
}

/// bilinear value of a patch of `make_patch` at offset (x, y) from its centre; None outside
#[inline]
pub fn patch_samp(t: &[f32], m: i32, x: Real, y: Real) -> Option<f32> {
    let (fx, fy) = (x + m as Real, y + m as Real);
    let w = 2 * m + 1;
    let (ix, iy) = (fx.floor() as i32, fy.floor() as i32);
    if ix < 0 || iy < 0 || ix + 1 >= w || iy + 1 >= w {
        return None;
    }
    let (ax, ay) = ((fx - ix as Real) as f32, (fy - iy as Real) as f32);
    let k = (iy * w + ix) as usize;
    let (a, b, c, d) = (t[k], t[k + 1], t[k + w as usize], t[k + w as usize + 1]);
    Some((1.0 - ay) * ((1.0 - ax) * a + ax * b) + ay * ((1.0 - ax) * c + ax * d))
}

/// (PHXBLUR) one linearization of the cross-blurred cost at level-0 position p: the template smeared with
/// the target's kernel (the segment `vt` in host pixels, `ns` points; from the patch with margin `tm`, half width m)
/// against the image smeared with the host's kernel (the segment `vh` in target pixels); gradients of the smeared
/// image. The same cost as `linearize_in` otherwise (gain of the target patch, zncc, rms).
#[allow(clippy::too_many_arguments)]
pub fn linearize_xblur(im: &Img, pat: &Pattern, tm: &[f32], m: i32, a: &M2, p: &V2, vt: &V2, vh: &V2, ns: usize) -> Option<Lin> {
    if let Some(thr) = sat_thr() {
        return linearize_xblur_masked(im, pat, tm, m, a, p, vt, vh, ns, thr).map(|x| x.0);
    }
    let n = pat.off.len();
    let (mut iv, mut gx, mut gy, mut tv) = (vec![0.0 as Real; n], vec![0.0 as Real; n], vec![0.0 as Real; n], vec![0.0 as Real; n]);
    let ns = ns.max(1);
    for (k, o) in pat.off.iter().enumerate() {
        let (mut si, mut sx, mut sy, mut st) = (0.0 as Real, 0.0 as Real, 0.0 as Real, 0.0 as Real);
        for j in 0..ns {
            let s = if ns == 1 { 0.0 } else { j as Real / (ns - 1) as Real - 0.5 };
            st += patch_samp(tm, m, o.x + s * vt.x, o.y + s * vt.y)? as Real;
            let (qx, qy) = (p.x + a[(0, 0)] * o.x + a[(0, 1)] * o.y + s * vh.x, p.y + a[(1, 0)] * o.x + a[(1, 1)] * o.y + s * vh.y);
            if !im.inside(qx, qy) {
                return None;
            }
            let (v, dx, dy) = im.samp(qx, qy);
            si += v as Real;
            sx += dx as Real;
            sy += dy as Real;
        }
        let f = 1.0 / ns as Real;
        iv[k] = si * f;
        gx[k] = sx * f;
        gy[k] = sy * f;
        tv[k] = st * f;
    }
    let nf = n as Real;
    let (mi, mt, mgx, mgy) = (iv.iter().sum::<Real>() / nf, tv.iter().sum::<Real>() / nf, gx.iter().sum::<Real>() / nf, gy.iter().sum::<Real>() / nf);
    let (mut sii, mut sit, mut stt) = (0.0 as Real, 0.0 as Real, 0.0 as Real);
    for k in 0..n {
        let (av, t2) = (iv[k] - mi, tv[k] - mt);
        sii += av * av;
        sit += av * t2;
        stt += t2 * t2;
    }
    if sii < 1e-3 * nf || stt < 1e-3 * nf {
        return None;
    }
    let al = (sit / sii).max(0.5).min(2.0);
    let (mut h00, mut h10, mut h11, mut b0, mut b1, mut rr) = (0.0 as Real, 0.0 as Real, 0.0 as Real, 0.0 as Real, 0.0 as Real, 0.0 as Real);
    for k in 0..n {
        let r = al * (iv[k] - mi) - (tv[k] - mt);
        let (j0, j1) = (al * (gx[k] - mgx), al * (gy[k] - mgy));
        h00 += j0 * j0;
        h10 += j1 * j0;
        h11 += j1 * j1;
        b0 += j0 * r;
        b1 += j1 * r;
        rr += r * r;
    }
    Some(Lin { h: M2::new(h00, h10, h10, h11), b: V2::new(b0, b1), zncc: sit / (sii * stt).sqrt(), rms: (rr / nf).sqrt() })
}

/// (PHXBLUR) Gauss-Newton at level 0 on the cross-blurred cost from p (as `align` at its finest level, the
/// same step rule and floor), then the result at the place found
#[allow(clippy::too_many_arguments)]
pub fn align_xblur(im: &Img, pat: &Pattern, tm: &[f32], m: i32, a: &M2, p: &mut V2, vt: &V2, vh: &V2, ns: usize, floor_g: Real) -> Option<AlignOut> {
    align_xblur_c(im, pat, tm, m, a, p, vt, vh, ns, floor_g, false).map(|x| x.0)
}

/// What the iterations of a cross-blurred alignment did: ended by a step under the tolerance (`conv`) or by the
/// limit on the steps; the steps taken; the lengths of the last six (px, before the limit of 1 px per step); the
/// correlation of the cross-blurred cost at the start (`z0`, the plain alignment's place), the best one among the
/// places linearized (`zb`), the linearizations (`nl`) and, damped, the halvings of a step (`back`).
#[derive(Clone, Copy, Debug, Default)]
pub struct XbIt {
    pub conv: bool,
    pub n: usize,
    pub last: [Real; 6],
    pub z0: Real,
    pub zb: Real,
    pub nl: usize,
    pub back: usize,
}
impl XbIt {
    fn push(&mut self, sn: Real) {
        self.last.rotate_left(1);
        self.last[5] = sn;
        self.n += 1;
    }
}

/// (PHXBCONV=2) the cross-blurred alignment with a damped iteration: the Gauss-Newton step of `align_xblur` (the same
/// rule, floor and limit of 1 px) is taken only when the rms residual at the place it leads to is lower; otherwise it
/// is halved until it is, or until it is shorter than the stop tolerance (then the place is a minimum along the step
/// to that tolerance: converged). The undamped iteration does not converge for over a quarter of the alignments at
/// night (its steps grow or go back and forth), and what it ends with is then a function of the last bit of its
/// start. At most `stop().0` steps and twice as many linearizations; a trial that leaves the image or has no
/// contrast counts as no improvement. The result is never worse than the start in rms.
#[allow(clippy::too_many_arguments)]
fn align_xblur_damped(im: &Img, pat: &Pattern, tm: &[f32], m: i32, a: &M2, p: &mut V2, vt: &V2, vh: &V2, ns: usize, floor_g: Real) -> Option<(AlignOut, XbIt)> {
    let n = pat.off.len() as Real;
    let (nmax, tol) = stop();
    let mut pl = *p;
    let mut li = linearize_xblur(im, pat, tm, m, a, &pl, vt, vh, ns)?;
    let mut xi = XbIt { z0: li.zncc, zb: li.zncc, nl: 1, ..Default::default() };
    'it: while xi.n < nmax {
        let (lam, v) = eig2(&li.h);
        let mut step = V2::zeros();
        for j in 0..2 {
            if lam[j] - floor_g * n > 0.0 && lam[j] > 1e-3 * lam[1] {
                let s = (v[(0, j)] * li.b.x + v[(1, j)] * li.b.y) / lam[j];
                step.x -= v[(0, j)] * s;
                step.y -= v[(1, j)] * s;
            }
        }
        let sn = step.norm();
        xi.push(sn);
        if sn < tol {
            xi.conv = true;
            break;
        }
        let mut len = sn;
        if sn > 1.0 {
            step /= sn;
            len = 1.0;
        }
        loop {
            if xi.nl >= 2 * nmax {
                break 'it;
            }
            xi.nl += 1;
            if let Some(l2) = linearize_xblur(im, pat, tm, m, a, &(pl + step), vt, vh, ns) {
                if l2.rms < li.rms {
                    pl += step;
                    li = l2;
                    break;
                }
            }
            step *= 0.5;
            len *= 0.5;
            xi.back += 1;
            if len < tol {
                xi.conv = true;
                break 'it;
            }
        }
    }
    xi.zb = li.zncc;
    let (lam, v) = eig2(&li.h);
    let mut h = M2::zeros();
    for j in 0..2 {
        let s = (lam[j] - floor_g * n).max(0.0);
        let u = V2::new(v[(0, j)], v[(1, j)]);
        h += s * u * u.transpose();
    }
    *p = pl;
    Some((AlignOut { h, zncc: li.zncc, rms: li.rms }, xi))
}

/// `align_xblur` with the account of its iterations (PHXBCONV, PHALNDBG); the same arithmetic. With PHSATMASK the
/// account says converged without looking (the masked alignment keeps none). `damp`: the damped iteration instead
/// (`align_xblur_damped`; not with PHSATMASK).
#[allow(clippy::too_many_arguments)]
pub fn align_xblur_c(im: &Img, pat: &Pattern, tm: &[f32], m: i32, a: &M2, p: &mut V2, vt: &V2, vh: &V2, ns: usize, floor_g: Real, damp: bool) -> Option<(AlignOut, XbIt)> {
    if let Some(thr) = sat_thr() {
        return align_xblur_masked(im, pat, tm, m, a, p, vt, vh, ns, floor_g, thr).map(|o| (o, XbIt { conv: true, ..Default::default() }));
    }
    if damp {
        return align_xblur_damped(im, pat, tm, m, a, p, vt, vh, ns, floor_g);
    }
    let n = pat.off.len() as Real;
    let mut pl = *p;
    let mut xi = XbIt::default();
    for _ in 0..stop().0 {
        let li = linearize_xblur(im, pat, tm, m, a, &pl, vt, vh, ns)?;
        if xi.nl == 0 {
            xi.z0 = li.zncc;
            xi.zb = li.zncc;
        }
        xi.nl += 1;
        xi.zb = xi.zb.max(li.zncc);
        let (lam, v) = eig2(&li.h);
        let mut step = V2::zeros();
        for j in 0..2 {
            if lam[j] - floor_g * n > 0.0 && lam[j] > 1e-3 * lam[1] {
                let s = (v[(0, j)] * li.b.x + v[(1, j)] * li.b.y) / lam[j];
                step.x -= v[(0, j)] * s;
                step.y -= v[(1, j)] * s;
            }
        }
        let sn = step.norm();
        if sn > 1.0 {
            step /= sn;
        }
        pl += step;
        xi.push(sn);
        if sn < stop().1 {
            xi.conv = true;
            break;
        }
    }
    let li = linearize_xblur(im, pat, tm, m, a, &pl, vt, vh, ns)?;
    xi.nl += 1;
    xi.zb = xi.zb.max(li.zncc);
    let (lam, v) = eig2(&li.h);
    let mut h = M2::zeros();
    for j in 0..2 {
        let s = (lam[j] - floor_g * n).max(0.0);
        let u = V2::new(v[(0, j)], v[(1, j)]);
        h += s * u * u.transpose();
    }
    *p = pl;
    Some((AlignOut { h, zncc: li.zncc, rms: li.rms }, xi))
}

/// (PHXBLUR=2) the smallest common blur of the host's smear segment `vh` and the target's `vt`, both in target pixels:
/// with A = vh vh^T / 12 (the template's blur) and B = vt vt^T / 12 (the image's), the least-trace symmetric matrix
/// dominating both is D = A + (B - A)_+ = B + (A - B)_+. Returned: the extra segment of the template `et`
/// (et et^T / 12 = (B - A)_+) and of the image `ei` (ei ei^T / 12 = (A - B)_+), in target pixels (signs arbitrary).
/// S = vt vt^T - vh vh^T (12 (B - A)) has det -(vt x vh)^2 <= 0: one eigenvalue >= 0 and one <= 0; the smaller in
/// magnitude is taken from the determinant (no cancellation). Equal segments (or opposite ones): both zero.
pub fn xblur_extra(vh: &V2, vt: &V2) -> (V2, V2) {
    let p = vt.x * vt.x - vh.x * vh.x;
    let q = vt.x * vt.y - vh.x * vh.y;
    let r = vt.y * vt.y - vh.y * vh.y;
    let (m, h) = (0.5 * (p + r), 0.5 * (p - r));
    let d = h.hypot(q);
    if !(d > 0.0) {
        return (V2::zeros(), V2::zeros());
    }
    let cr = vt.x * vh.y - vt.y * vh.x;
    let det = -cr * cr;
    let (lp, ln) = if m >= 0.0 {
        let lp = m + d;
        (lp, det / lp)
    } else {
        let ln = m - d;
        (det / ln, ln)
    };
    // eigenvector of the larger eigenvalue m + d at angle th, tan(2 th) = q / h; the other one perpendicular
    let th = 0.5 * q.atan2(h);
    let (sn, cs) = th.sin_cos();
    let (ep, en) = (V2::new(cs, sn), V2::new(-sn, cs));
    (lp.max(0.0).sqrt() * ep, (-ln).max(0.0).sqrt() * en)
}

/// (PHXBLUR=3) the linear common blur of the host's smear segment `vh` (h, the template's blur) and the target's `vt`
/// (t, the image's), both in target pixels, segment lengths adding rather than their squares. A segment and its
/// negative are the same blur: when t . h < 0, t is replaced by -t (at most 90 degrees between them). Bisector
/// b = normalize(h / |h| + t / |t|); common part c = (s . b) b with s the shorter of h and t (c = 0 when either is
/// shorter than 1e-6 px). Returned: the extra segment of the template `et` = k (t - c) and of the image
/// `ei` = k (h - c), with 0 < k <= 1 (`PHXBK`); with k = 1, h + et = t + ei = h + t - c. Parallel segments of 3 px
/// (template) and 4 px (image) give et of 1 px along them and ei = 0; equal segments nothing; one segment zero: the
/// other patch takes the whole non-zero one.
pub fn xblur_linear(vh: &V2, vt: &V2, k: Real) -> (V2, V2) {
    let h = *vh;
    let t = if vt.dot(&h) < 0.0 { -*vt } else { *vt };
    let (nh, nt) = (h.norm(), t.norm());
    let c = if nh < 1e-6 || nt < 1e-6 {
        V2::zeros()
    } else {
        let b = (h / nh + t / nt).normalize();
        let s = if nh <= nt { h } else { t };
        s.dot(&b) * b
    };
    (k * (t - c), k * (h - c))
}

/// `SelfAdjointEigenSolver<Matrix2d>(h)`: eigenvalues in increasing order and the eigenvectors in the columns. Reads
/// the lower triangle. (Eigen 3.4: scaling by the largest coefficient, implicit symmetric QR steps with Wilkinson
/// shift on the 2x2 tridiagonal matrix, sort.)
pub fn eig2(h: &M2) -> ([Real; 2], M2) {
    let (m00, m10, m11) = (h[(0, 0)], h[(1, 0)], h[(1, 1)]);
    // (maxCoeff over the matrix whose upper triangle is zero)
    let mut scale = m00.abs();
    if m10.abs() > scale {
        scale = m10.abs();
    }
    if 0.0 > scale {
        scale = 0.0;
    }
    if m11.abs() > scale {
        scale = m11.abs();
    }
    if scale == 0.0 {
        scale = 1.0;
    }
    let mut d = [m00 / scale, m11 / scale];
    let mut e = m10 / scale;
    // eigenvectors: the Householder sequence of the tridiagonalization of a 2x2 matrix is the identity
    let mut q = [[1.0 as Real, 0.0], [0.0, 1.0]]; // q[row][col]
    let consider_as_zero = Real::MIN_POSITIVE;
    let precision_inv = 1.0 / Real::EPSILON;
    let mut iter = 0;
    let mut ok = true;
    loop {
        if e.abs() < consider_as_zero {
            e = 0.0;
        } else {
            let s = precision_inv * e;
            if s * s <= d[0].abs() + d[1].abs() {
                e = 0.0;
            }
        }
        if e == 0.0 {
            break;
        }
        iter += 1;
        if iter > 30 * 2 {
            ok = false;
            break;
        }
        // tridiagonal_qr_step(start = 0, end = 1)
        let td = (d[0] - d[1]) * 0.5;
        let mut mu = d[1];
        if td == 0.0 {
            mu -= e.abs();
        } else if e != 0.0 {
            let e2 = e * e;
            // numext::hypot
            let (ax, ay) = (td.abs(), e.abs());
            let hy = {
                let p = if ax < ay { ay } else { ax };
                if p == 0.0 {
                    0.0
                } else {
                    let qp = (if ax < ay { ax } else { ay }) / p;
                    p * (1.0 + qp * qp).sqrt()
                }
            };
            if e2 == 0.0 {
                mu -= e / ((td + if td > 0.0 { hy } else { -hy }) / e);
            } else {
                mu -= e2 / (td + if td > 0.0 { hy } else { -hy });
            }
        }
        let x = d[0] - mu;
        let z = e;
        if z != 0.0 {
            // JacobiRotation::makeGivens(x, z)
            let (c, s);
            if x == 0.0 {
                c = 0.0;
                s = if z < 0.0 { 1.0 } else { -1.0 };
            } else if x.abs() > z.abs() {
                let t = z / x;
                let mut u = (1.0 + t * t).sqrt();
                if x < 0.0 {
                    u = -u;
                }
                c = 1.0 / u;
                s = -t * c;
            } else {
                let t = x / z;
                let mut u = (1.0 + t * t).sqrt();
                if z < 0.0 {
                    u = -u;
                }
                s = -1.0 / u;
                c = -t * s;
            }
            // T = G' T G
            let sdk = s * d[0] + c * e;
            let dkp1 = s * e + c * d[1];
            d[0] = c * (c * d[0] - s * e) - s * (c * e - s * d[1]);
            d[1] = s * sdk + c * dkp1;
            e = c * sdk - s * dkp1;
            // Q = Q G (columns 0 and 1)
            if !(c == 1.0 && s == 0.0) {
                for row in q.iter_mut() {
                    let (xi, yi) = (row[0], row[1]);
                    row[0] = c * xi - s * yi;
                    row[1] = s * xi + c * yi;
                }
            }
        }
    }
    if ok && d[1] < d[0] {
        d.swap(0, 1);
        for row in q.iter_mut() {
            row.swap(0, 1);
        }
    }
    ([d[0] * scale, d[1] * scale], M2::new(q[0][0], q[0][1], q[1][0], q[1][1]))
}

/// One linearization of the photometric cost of a template at level-l position pl
#[derive(Clone, Copy, Debug)]
pub struct Lin {
    pub h: M2,
    pub b: V2,
    pub zncc: Real,
    pub rms: Real,
}

/// `linearizeAt`: None when the patch leaves the image or has no contrast. `a` is the 2x2 warp of the pattern.
pub fn linearize_at(im: &Img, pat: &Pattern, t: &[f32], a: &M2, pl: &V2) -> Option<Lin> {
    if let Some(thr) = sat_thr() {
        return linearize_at_masked(im, pat, t, a, pl, thr).map(|x| x.0);
    }
    // (scratch for the samples: on the stack for the usual pattern sizes, 5x5 by default)
    let n = pat.off.len();
    if n <= 32 {
        let mut buf = [[0f32; 32]; 3];
        let [i, gx, gy] = &mut buf;
        linearize_in(im, pat, t, a, pl, &mut i[..n], &mut gx[..n], &mut gy[..n])
    } else if n <= 128 {
        let mut buf = [[0f32; 128]; 3];
        let [i, gx, gy] = &mut buf;
        linearize_in(im, pat, t, a, pl, &mut i[..n], &mut gx[..n], &mut gy[..n])
    } else {
        let (mut i, mut gx, mut gy) = (vec![0f32; n], vec![0f32; n], vec![0f32; n]);
        linearize_in(im, pat, t, a, pl, &mut i, &mut gx, &mut gy)
    }
}

/// The samples of the pattern from offset k0 on: bilinear value and gradient at pl + a (offset). False: a sample
/// is not inside the image.
#[allow(clippy::too_many_arguments)]
#[inline]
fn sample_scalar(im: &Img, pat: &Pattern, a: &M2, pl: &V2, k0: usize, iv: &mut [f32], gx: &mut [f32], gy: &mut [f32]) -> bool {
    let (a00, a01, a10, a11) = (a[(0, 0)], a[(0, 1)], a[(1, 0)], a[(1, 1)]);
    for k in k0..pat.off.len() {
        let o = &pat.off[k];
        let sx = pl.x + (a00 * o.x + a01 * o.y);
        let sy = pl.y + (a10 * o.x + a11 * o.y);
        if !im.inside(sx, sy) {
            return false;
        }
        let (v, dx, dy) = im.samp(sx, sy);
        iv[k] = v;
        gx[k] = dx;
        gy[k] = dy;
    }
    true
}
/// `sample_scalar` four samples at a time (AVX2): the same operations on every sample, in the same order and
/// precision (positions in double, interpolation in single, no fused multiply-add), so the same bits.
/// (safety: the caller has checked that the processor has AVX2)
#[cfg(not(feature = "f32"))]
#[target_feature(enable = "avx2")]
unsafe fn sample_avx2(im: &Img, pat: &Pattern, a: &M2, pl: &V2, iv: &mut [f32], gx: &mut [f32], gy: &mut [f32]) -> bool {
    use std::arch::x86_64::*;
    let n = pat.off.len();
    assert!(iv.len() >= n && gx.len() >= n && gy.len() >= n && im.d.len() >= im.w * im.h && im.w * im.h < i32::MAX as usize);
    let (a00, a01, a10, a11) = (_mm256_set1_pd(a[(0, 0)]), _mm256_set1_pd(a[(0, 1)]), _mm256_set1_pd(a[(1, 0)]), _mm256_set1_pd(a[(1, 1)]));
    let (plx, ply) = (_mm256_set1_pd(pl.x), _mm256_set1_pd(pl.y));
    let (one_d, xmax, ymax) = (_mm256_set1_pd(1.0), _mm256_set1_pd(im.w as Real - 2.0), _mm256_set1_pd(im.h as Real - 2.0));
    let (one, wi) = (_mm_set1_ps(1.0), _mm_set1_epi32(im.w as i32));
    let d = im.d.as_ptr();
    let mut k = 0;
    while k + 4 <= n {
        let o = &pat.off[k..k + 4];
        let ox = _mm256_set_pd(o[3].x, o[2].x, o[1].x, o[0].x);
        let oy = _mm256_set_pd(o[3].y, o[2].y, o[1].y, o[0].y);
        let sx = _mm256_add_pd(plx, _mm256_add_pd(_mm256_mul_pd(a00, ox), _mm256_mul_pd(a01, oy)));
        let sy = _mm256_add_pd(ply, _mm256_add_pd(_mm256_mul_pd(a10, ox), _mm256_mul_pd(a11, oy)));
        // inside: x >= 1, y >= 1, x < w - 2, y < h - 2 (the four pixels around every sample exist)
        let ok = _mm256_and_pd(_mm256_and_pd(_mm256_cmp_pd(sx, one_d, _CMP_GE_OQ), _mm256_cmp_pd(sy, one_d, _CMP_GE_OQ)), _mm256_and_pd(_mm256_cmp_pd(sx, xmax, _CMP_LT_OQ), _mm256_cmp_pd(sy, ymax, _CMP_LT_OQ)));
        if _mm256_movemask_pd(ok) != 0xf {
            return false;
        }
        let (ix, iy) = (_mm256_cvttpd_epi32(sx), _mm256_cvttpd_epi32(sy));
        let fx = _mm256_cvtpd_ps(_mm256_sub_pd(sx, _mm256_cvtepi32_pd(ix)));
        let fy = _mm256_cvtpd_ps(_mm256_sub_pd(sy, _mm256_cvtepi32_pd(iy)));
        let idx = _mm_add_epi32(_mm_mullo_epi32(iy, wi), ix);
        // the four pixels of every sample: two loads of two pixels per sample (the pair on the row and the pair
        // below it), then transposed; the gather instruction is several times slower than these loads on the
        // processors where it is microcoded
        let mut ii = [0i32; 4];
        _mm_storeu_si128(ii.as_mut_ptr() as *mut __m128i, idx);
        let ld = |i: i32, o: usize| _mm_castpd_ps(_mm_load_sd(d.add(i as usize + o) as *const f64));
        let (t01, t23) = (_mm_unpacklo_ps(ld(ii[0], 0), ld(ii[1], 0)), _mm_unpacklo_ps(ld(ii[2], 0), ld(ii[3], 0)));
        let (b01, b23) = (_mm_unpacklo_ps(ld(ii[0], im.w), ld(ii[1], im.w)), _mm_unpacklo_ps(ld(ii[2], im.w), ld(ii[3], im.w)));
        let (pa, pb, pc, pe) = (_mm_movelh_ps(t01, t23), _mm_movehl_ps(t23, t01), _mm_movelh_ps(b01, b23), _mm_movehl_ps(b23, b01));
        let (ofx, ofy) = (_mm_sub_ps(one, fx), _mm_sub_ps(one, fy));
        // v = (1 - fy) ((1 - fx) a + fx b) + fy ((1 - fx) c + fx e)
        let v = _mm_add_ps(_mm_mul_ps(ofy, _mm_add_ps(_mm_mul_ps(ofx, pa), _mm_mul_ps(fx, pb))), _mm_mul_ps(fy, _mm_add_ps(_mm_mul_ps(ofx, pc), _mm_mul_ps(fx, pe))));
        // gx = (1 - fy) (b - a) + fy (e - c); gy = (1 - fx) (c - a) + fx (e - b)
        let dx = _mm_add_ps(_mm_mul_ps(ofy, _mm_sub_ps(pb, pa)), _mm_mul_ps(fy, _mm_sub_ps(pe, pc)));
        let dy = _mm_add_ps(_mm_mul_ps(ofx, _mm_sub_ps(pc, pa)), _mm_mul_ps(fx, _mm_sub_ps(pe, pb)));
        _mm_storeu_ps(iv.as_mut_ptr().add(k), v);
        _mm_storeu_ps(gx.as_mut_ptr().add(k), dx);
        _mm_storeu_ps(gy.as_mut_ptr().add(k), dy);
        k += 4;
    }
    sample_scalar(im, pat, a, pl, k, iv, gx, gy)
}

/// The sums of `linearize_in` four samples at a time (AVX2, FMA): the means, then the second moments of the
/// centred values (patch a, template t, gradients g0, g1), from which the normal equations follow:
/// H = al^2 [g0 g0, g0 g1; g0 g1, g1 g1], b = al (al [g0 a; g1 a] - [g0 t; g1 t]), |r|^2 = al^2 aa - 2 al at + tt.
/// The same quantities as the scalar form, summed in another order (rounding differs).
/// (safety: the caller has checked that the processor has AVX2 and FMA; the slices have the same length)
#[cfg(not(feature = "f32"))]
#[target_feature(enable = "avx2,fma")]
unsafe fn lin_sums_avx2(iv: &[f32], gx: &[f32], gy: &[f32], t: &[f32]) -> Option<Lin> {
    use std::arch::x86_64::*;
    let n = iv.len();
    assert!(gx.len() == n && gy.len() == n && t.len() == n);
    let nf = n as Real;
    #[inline(always)]
    unsafe fn hsum(v: __m256d) -> Real {
        // (v0 + v1) + (v2 + v3)
        let h = _mm_hadd_pd(_mm256_castpd256_pd128(v), _mm256_extractf128_pd(v, 1));
        _mm_cvtsd_f64(_mm_add_sd(h, _mm_unpackhi_pd(h, h)))
    }
    let n4 = n / 4 * 4;
    let (mut si, mut st, mut s0, mut s1) = (_mm256_setzero_pd(), _mm256_setzero_pd(), _mm256_setzero_pd(), _mm256_setzero_pd());
    let mut k = 0;
    while k < n4 {
        si = _mm256_add_pd(si, _mm256_cvtps_pd(_mm_loadu_ps(iv.as_ptr().add(k))));
        st = _mm256_add_pd(st, _mm256_cvtps_pd(_mm_loadu_ps(t.as_ptr().add(k))));
        s0 = _mm256_add_pd(s0, _mm256_cvtps_pd(_mm_loadu_ps(gx.as_ptr().add(k))));
        s1 = _mm256_add_pd(s1, _mm256_cvtps_pd(_mm_loadu_ps(gy.as_ptr().add(k))));
        k += 4;
    }
    let (mut mi, mut mt, mut m0, mut m1) = (hsum(si), hsum(st), hsum(s0), hsum(s1));
    for k in n4..n {
        mi += iv[k] as Real;
        mt += t[k] as Real;
        m0 += gx[k] as Real;
        m1 += gy[k] as Real;
    }
    mi /= nf;
    mt /= nf;
    m0 /= nf;
    m1 /= nf;
    let (vi, vt, v0, v1) = (_mm256_set1_pd(mi), _mm256_set1_pd(mt), _mm256_set1_pd(m0), _mm256_set1_pd(m1));
    let z = _mm256_setzero_pd();
    let (mut aa, mut at, mut tt, mut g00, mut g01, mut g11, mut g0a, mut g0t, mut g1a, mut g1t) = (z, z, z, z, z, z, z, z, z, z);
    let mut k = 0;
    while k < n4 {
        let a = _mm256_sub_pd(_mm256_cvtps_pd(_mm_loadu_ps(iv.as_ptr().add(k))), vi);
        let tv = _mm256_sub_pd(_mm256_cvtps_pd(_mm_loadu_ps(t.as_ptr().add(k))), vt);
        let g0 = _mm256_sub_pd(_mm256_cvtps_pd(_mm_loadu_ps(gx.as_ptr().add(k))), v0);
        let g1 = _mm256_sub_pd(_mm256_cvtps_pd(_mm_loadu_ps(gy.as_ptr().add(k))), v1);
        aa = _mm256_fmadd_pd(a, a, aa);
        at = _mm256_fmadd_pd(a, tv, at);
        tt = _mm256_fmadd_pd(tv, tv, tt);
        g00 = _mm256_fmadd_pd(g0, g0, g00);
        g01 = _mm256_fmadd_pd(g0, g1, g01);
        g11 = _mm256_fmadd_pd(g1, g1, g11);
        g0a = _mm256_fmadd_pd(g0, a, g0a);
        g0t = _mm256_fmadd_pd(g0, tv, g0t);
        g1a = _mm256_fmadd_pd(g1, a, g1a);
        g1t = _mm256_fmadd_pd(g1, tv, g1t);
        k += 4;
    }
    let mut m = [hsum(aa), hsum(at), hsum(tt), hsum(g00), hsum(g01), hsum(g11), hsum(g0a), hsum(g0t), hsum(g1a), hsum(g1t)];
    for k in n4..n {
        let (a, tv, g0, g1) = (iv[k] as Real - mi, t[k] as Real - mt, gx[k] as Real - m0, gy[k] as Real - m1);
        m[0] += a * a;
        m[1] += a * tv;
        m[2] += tv * tv;
        m[3] += g0 * g0;
        m[4] += g0 * g1;
        m[5] += g1 * g1;
        m[6] += g0 * a;
        m[7] += g0 * tv;
        m[8] += g1 * a;
        m[9] += g1 * tv;
    }
    let (sii, sit, stt) = (m[0], m[1], m[2]);
    if sii < 1e-3 * nf || stt < 1e-3 * nf {
        return None;
    }
    let al = (sit / sii).max(0.5).min(2.0); // gain of the target patch
    let al2 = al * al;
    let rr = (al2 * sii - 2.0 * al * sit + stt).max(0.0);
    Some(Lin {
        h: M2::new(al2 * m[3], al2 * m[4], al2 * m[4], al2 * m[5]),
        b: V2::new(al * (al * m[6] - m[7]), al * (al * m[8] - m[9])),
        zncc: sit / (sii * stt).sqrt(),
        rms: (rr / nf).sqrt(),
    })
}

/// `sample_avx2` in single precision (positions in single precision, as `sample_scalar` computes them then): four
/// samples at a time, the operations of the scalar form in the same order, so the same bits.
/// (safety: the caller has checked that the processor has AVX2)
#[cfg(feature = "f32")]
#[target_feature(enable = "avx2")]
unsafe fn sample_avx2(im: &Img, pat: &Pattern, a: &M2, pl: &V2, iv: &mut [f32], gx: &mut [f32], gy: &mut [f32]) -> bool {
    use std::arch::x86_64::*;
    let n = pat.off.len();
    assert!(iv.len() >= n && gx.len() >= n && gy.len() >= n && im.d.len() >= im.w * im.h && im.w * im.h < i32::MAX as usize);
    let (a00, a01, a10, a11) = (_mm_set1_ps(a[(0, 0)]), _mm_set1_ps(a[(0, 1)]), _mm_set1_ps(a[(1, 0)]), _mm_set1_ps(a[(1, 1)]));
    let (plx, ply) = (_mm_set1_ps(pl.x), _mm_set1_ps(pl.y));
    let (one, xmax, ymax) = (_mm_set1_ps(1.0), _mm_set1_ps(im.w as Real - 2.0), _mm_set1_ps(im.h as Real - 2.0));
    let wi = _mm_set1_epi32(im.w as i32);
    let d = im.d.as_ptr();
    let mut k = 0;
    while k + 4 <= n {
        let o = &pat.off[k..k + 4];
        let ox = _mm_set_ps(o[3].x, o[2].x, o[1].x, o[0].x);
        let oy = _mm_set_ps(o[3].y, o[2].y, o[1].y, o[0].y);
        let sx = _mm_add_ps(plx, _mm_add_ps(_mm_mul_ps(a00, ox), _mm_mul_ps(a01, oy)));
        let sy = _mm_add_ps(ply, _mm_add_ps(_mm_mul_ps(a10, ox), _mm_mul_ps(a11, oy)));
        let ok = _mm_and_ps(_mm_and_ps(_mm_cmpge_ps(sx, one), _mm_cmpge_ps(sy, one)), _mm_and_ps(_mm_cmplt_ps(sx, xmax), _mm_cmplt_ps(sy, ymax)));
        if _mm_movemask_ps(ok) != 0xf {
            return false;
        }
        let (ix, iy) = (_mm_cvttps_epi32(sx), _mm_cvttps_epi32(sy));
        let fx = _mm_sub_ps(sx, _mm_cvtepi32_ps(ix));
        let fy = _mm_sub_ps(sy, _mm_cvtepi32_ps(iy));
        let idx = _mm_add_epi32(_mm_mullo_epi32(iy, wi), ix);
        let mut ii = [0i32; 4];
        _mm_storeu_si128(ii.as_mut_ptr() as *mut __m128i, idx);
        let ld = |i: i32, o: usize| _mm_castpd_ps(_mm_load_sd(d.add(i as usize + o) as *const f64));
        let (t01, t23) = (_mm_unpacklo_ps(ld(ii[0], 0), ld(ii[1], 0)), _mm_unpacklo_ps(ld(ii[2], 0), ld(ii[3], 0)));
        let (b01, b23) = (_mm_unpacklo_ps(ld(ii[0], im.w), ld(ii[1], im.w)), _mm_unpacklo_ps(ld(ii[2], im.w), ld(ii[3], im.w)));
        let (pa, pb, pc, pe) = (_mm_movelh_ps(t01, t23), _mm_movehl_ps(t23, t01), _mm_movelh_ps(b01, b23), _mm_movehl_ps(b23, b01));
        let (ofx, ofy) = (_mm_sub_ps(one, fx), _mm_sub_ps(one, fy));
        let v = _mm_add_ps(_mm_mul_ps(ofy, _mm_add_ps(_mm_mul_ps(ofx, pa), _mm_mul_ps(fx, pb))), _mm_mul_ps(fy, _mm_add_ps(_mm_mul_ps(ofx, pc), _mm_mul_ps(fx, pe))));
        let dx = _mm_add_ps(_mm_mul_ps(ofy, _mm_sub_ps(pb, pa)), _mm_mul_ps(fy, _mm_sub_ps(pe, pc)));
        let dy = _mm_add_ps(_mm_mul_ps(ofx, _mm_sub_ps(pc, pa)), _mm_mul_ps(fx, _mm_sub_ps(pe, pb)));
        _mm_storeu_ps(iv.as_mut_ptr().add(k), v);
        _mm_storeu_ps(gx.as_mut_ptr().add(k), dx);
        _mm_storeu_ps(gy.as_mut_ptr().add(k), dy);
        k += 4;
    }
    sample_scalar(im, pat, a, pl, k, iv, gx, gy)
}

/// `lin_sums_avx2` in single precision: the same sums in the same order (four lanes, fused multiply-add), as the
/// GPU kernels of the front end reproduce them (`ph_sums_simd`).
/// (safety: the caller has checked that the processor has AVX2 and FMA; the slices have the same length)
#[cfg(feature = "f32")]
#[target_feature(enable = "avx2,fma")]
unsafe fn lin_sums_avx2(iv: &[f32], gx: &[f32], gy: &[f32], t: &[f32]) -> Option<Lin> {
    use std::arch::x86_64::*;
    let n = iv.len();
    assert!(gx.len() == n && gy.len() == n && t.len() == n);
    let nf = n as Real;
    #[inline(always)]
    unsafe fn hsum(v: __m128) -> Real {
        // (v0 + v1) + (v2 + v3)
        let mut q = [0.0f32; 4];
        _mm_storeu_ps(q.as_mut_ptr(), v);
        (q[0] + q[1]) + (q[2] + q[3])
    }
    let n4 = n / 4 * 4;
    let (mut si, mut st, mut s0, mut s1) = (_mm_setzero_ps(), _mm_setzero_ps(), _mm_setzero_ps(), _mm_setzero_ps());
    let mut k = 0;
    while k < n4 {
        si = _mm_add_ps(si, _mm_loadu_ps(iv.as_ptr().add(k)));
        st = _mm_add_ps(st, _mm_loadu_ps(t.as_ptr().add(k)));
        s0 = _mm_add_ps(s0, _mm_loadu_ps(gx.as_ptr().add(k)));
        s1 = _mm_add_ps(s1, _mm_loadu_ps(gy.as_ptr().add(k)));
        k += 4;
    }
    let (mut mi, mut mt, mut m0, mut m1) = (hsum(si), hsum(st), hsum(s0), hsum(s1));
    for k in n4..n {
        mi += iv[k];
        mt += t[k];
        m0 += gx[k];
        m1 += gy[k];
    }
    mi /= nf;
    mt /= nf;
    m0 /= nf;
    m1 /= nf;
    let (vi, vt, v0, v1) = (_mm_set1_ps(mi), _mm_set1_ps(mt), _mm_set1_ps(m0), _mm_set1_ps(m1));
    let z = _mm_setzero_ps();
    let (mut aa, mut at, mut tt, mut g00, mut g01, mut g11, mut g0a, mut g0t, mut g1a, mut g1t) = (z, z, z, z, z, z, z, z, z, z);
    let mut k = 0;
    while k < n4 {
        let a = _mm_sub_ps(_mm_loadu_ps(iv.as_ptr().add(k)), vi);
        let tv = _mm_sub_ps(_mm_loadu_ps(t.as_ptr().add(k)), vt);
        let g0 = _mm_sub_ps(_mm_loadu_ps(gx.as_ptr().add(k)), v0);
        let g1 = _mm_sub_ps(_mm_loadu_ps(gy.as_ptr().add(k)), v1);
        aa = _mm_fmadd_ps(a, a, aa);
        at = _mm_fmadd_ps(a, tv, at);
        tt = _mm_fmadd_ps(tv, tv, tt);
        g00 = _mm_fmadd_ps(g0, g0, g00);
        g01 = _mm_fmadd_ps(g0, g1, g01);
        g11 = _mm_fmadd_ps(g1, g1, g11);
        g0a = _mm_fmadd_ps(g0, a, g0a);
        g0t = _mm_fmadd_ps(g0, tv, g0t);
        g1a = _mm_fmadd_ps(g1, a, g1a);
        g1t = _mm_fmadd_ps(g1, tv, g1t);
        k += 4;
    }
    let mut m = [hsum(aa), hsum(at), hsum(tt), hsum(g00), hsum(g01), hsum(g11), hsum(g0a), hsum(g0t), hsum(g1a), hsum(g1t)];
    for k in n4..n {
        let (a, tv, g0, g1) = (iv[k] - mi, t[k] - mt, gx[k] - m0, gy[k] - m1);
        m[0] += a * a;
        m[1] += a * tv;
        m[2] += tv * tv;
        m[3] += g0 * g0;
        m[4] += g0 * g1;
        m[5] += g1 * g1;
        m[6] += g0 * a;
        m[7] += g0 * tv;
        m[8] += g1 * a;
        m[9] += g1 * tv;
    }
    let (sii, sit, stt) = (m[0], m[1], m[2]);
    if sii < 1e-3 * nf || stt < 1e-3 * nf {
        return None;
    }
    let al = (sit / sii).max(0.5).min(2.0); // gain of the target patch
    let al2 = al * al;
    let rr = (al2 * sii - 2.0 * al * sit + stt).max(0.0);
    Some(Lin {
        h: M2::new(al2 * m[3], al2 * m[4], al2 * m[4], al2 * m[5]),
        b: V2::new(al * (al * m[6] - m[7]), al * (al * m[8] - m[9])),
        zncc: sit / (sii * stt).sqrt(),
        rms: (rr / nf).sqrt(),
    })
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn linearize_in(im: &Img, pat: &Pattern, t: &[f32], a: &M2, pl: &V2, iv: &mut [f32], gx: &mut [f32], gy: &mut [f32]) -> Option<Lin> {
    let n = pat.off.len();
    let t = &t[..n];
    // the samples (value and gradient of the interpolant at every offset of the pattern), then their means
    let all_in = if crate::mat::simd() { unsafe { sample_avx2(im, pat, a, pl, iv, gx, gy) } } else { sample_scalar(im, pat, a, pl, 0, iv, gx, gy) };
    if !all_in {
        return None;
    }
    if crate::mat::simd() {
        return unsafe { lin_sums_avx2(&iv[..n], &gx[..n], &gy[..n], t) };
    }
    let (mut mi, mut mt, mut mgx, mut mgy) = (0.0 as Real, 0.0 as Real, 0.0 as Real, 0.0 as Real);
    for k in 0..n {
        mi += iv[k] as Real;
        mt += t[k] as Real;
        mgx += gx[k] as Real;
        mgy += gy[k] as Real;
    }
    let nf = n as Real;
    mi /= nf;
    mt /= nf;
    mgx /= nf;
    mgy /= nf;
    let (mut sii, mut sit, mut stt) = (0.0 as Real, 0.0 as Real, 0.0 as Real);
    for k in 0..n {
        let av = iv[k] as Real - mi;
        let tv = t[k] as Real - mt;
        sii += av * av;
        sit += av * tv;
        stt += tv * tv;
    }
    if sii < 1e-3 * nf || stt < 1e-3 * nf {
        return None;
    }
    let al = (sit / sii).max(0.5).min(2.0); // gain of the target patch
    let (mut h00, mut h10, mut h11) = (0.0 as Real, 0.0 as Real, 0.0 as Real);
    let (mut b0, mut b1) = (0.0 as Real, 0.0 as Real);
    let mut rr = 0.0 as Real;
    for k in 0..n {
        let r = al * (iv[k] as Real - mi) - (t[k] as Real - mt);
        let j0 = al * (gx[k] as Real - mgx);
        let j1 = al * (gy[k] as Real - mgy);
        h00 += j0 * j0;
        h10 += j1 * j0;
        h11 += j1 * j1;
        b0 += j0 * r;
        b1 += j1 * r;
        rr += r * r;
    }
    Some(Lin { h: M2::new(h00, h10, h10, h11), b: V2::new(b0, b1), zncc: sit / (sii * stt).sqrt(), rms: (rr / nf).sqrt() })
}

/// Result of an alignment: Gauss-Newton Hessian of the photometric cost at level 0 per unit intensity variance (the
/// gradient noise `floor_g` subtracted from its eigenvalues), correlation and rms residual at the aligned position.
#[derive(Clone, Copy, Debug)]
pub struct AlignOut {
    pub h: M2,
    pub zncc: Real,
    pub rms: Real,
}

/// `align`: the template `t` aligned on the pyramid `py` starting from p (level-0 pixels), from level `max_level`
/// down; `a` is the 2x2 warp of the pattern. `floor_g`: gradient noise (per pixel, squared) subtracted from the
/// eigenvalues of the Hessian, so that a pure edge has no information along itself; the step is taken along the
/// informative direction(s) only. None: the patch left the image or has no contrast at level 0 (p may have moved).
pub fn align(py: &[Img], pat: &Pattern, t: &[Vec<f32>], a: &M2, p: &mut V2, max_level: i32, floor_g: Real) -> Option<AlignOut> {
    if let Some(thr) = sat_thr() {
        return align_masked(py, pat, t, a, p, max_level, floor_g, thr);
    }
    if damp() {
        return align_damped(py, pat, t, a, p, max_level, floor_g);
    }
    let n = pat.off.len() as Real;
    let mut l = max_level.min(py.len() as i32 - 1);
    while l >= 0 {
        let lu = l as usize;
        l -= 1;
        if t[lu].is_empty() {
            continue;
        }
        let mut pl = V2::new(lvl(p.x, lu), lvl(p.y, lu));
        let mut ok = true;
        let mut hit = true;
        for _ in 0..stop().0 {
            let li = match linearize_at(&py[lu], pat, &t[lu], a, &pl) {
                Some(li) => li,
                None => {
                    ok = false;
                    break;
                }
            };
            let (lam, v) = eig2(&li.h); // ascending
            let mut step = V2::zeros();
            for j in 0..2 {
                if lam[j] - floor_g * n > 0.0 && lam[j] > 1e-3 * lam[1] {
                    let s = (v[(0, j)] * li.b.x + v[(1, j)] * li.b.y) / lam[j];
                    step.x -= v[(0, j)] * s;
                    step.y -= v[(1, j)] * s;
                }
            }
            let sn = (step.x * step.x + step.y * step.y).sqrt();
            if sn > 1.0 {
                step.x /= sn;
                step.y /= sn;
            }
            pl += step;
            if sn < stop().1 {
                hit = false;
                break;
            }
        }
        if !ok {
            if lu == 0 {
                return None;
            }
            continue; // coarse patch off the image: try the finer level from the same start
        }
        if lu == 0 {
            count0(hit);
        }
        *p = V2::new(unlvl(pl.x, lu), unlvl(pl.y, lu));
    }
    let li = linearize_at(&py[0], pat, &t[0], a, p)?;
    let (lam, v) = eig2(&li.h);
    let mut h = M2::zeros();
    for j in 0..2 {
        let s = (lam[j] - floor_g * n).max(0.0);
        let (sv0, sv1) = (s * v[(0, j)], s * v[(1, j)]);
        h[(0, 0)] += sv0 * v[(0, j)];
        h[(1, 0)] += sv1 * v[(0, j)];
        h[(0, 1)] += sv0 * v[(1, j)];
        h[(1, 1)] += sv1 * v[(1, j)];
    }
    Some(AlignOut { h, zncc: li.zncc, rms: li.rms })
}

/// The alignments whose finest level ran (`AL0[0]`) and, of those, the ones that ended there by the limit on the
/// steps rather than by a small step (`AL0[1]`); in the summary of a run. Counted by `align` and `align_damped`.
pub static AL0: [std::sync::atomic::AtomicU64; 2] = [std::sync::atomic::AtomicU64::new(0), std::sync::atomic::AtomicU64::new(0)];
#[inline]
fn count0(hit: bool) {
    AL0[0].fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    if hit {
        AL0[1].fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    }
}

/// (PHALIGNDAMP=1) the damped iteration for every alignment of the CPU front end (`align_damped`). Read once.
pub fn damp() -> bool {
    static V: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *V.get_or_init(|| crate::config::env("PHALIGNDAMP", 0.0) != 0.0)
}

/// (PHALIGNDAMP=1) `align` with a damped iteration at every level: the same Gauss-Newton step (rule, floor, limit
/// of 1 px), taken only when the rms residual at the place it leads to is lower; otherwise halved until it is or
/// until it is shorter than the stop tolerance (a minimum along the step to that tolerance). At most `stop().0`
/// steps and twice as many linearizations per level. A level whose patch is off the image at the start is passed
/// over (level 0: None), a trial off the image counts as no improvement. Not with PHSATMASK.
fn align_damped(py: &[Img], pat: &Pattern, t: &[Vec<f32>], a: &M2, p: &mut V2, max_level: i32, floor_g: Real) -> Option<AlignOut> {
    let n = pat.off.len() as Real;
    let (nmax, tol) = stop();
    let mut l = max_level.min(py.len() as i32 - 1);
    let mut last: Option<Lin> = None;
    while l >= 0 {
        let lu = l as usize;
        l -= 1;
        if t[lu].is_empty() {
            continue;
        }
        let mut pl = V2::new(lvl(p.x, lu), lvl(p.y, lu));
        let mut li = match linearize_at(&py[lu], pat, &t[lu], a, &pl) {
            Some(li) => li,
            None => {
                if lu == 0 {
                    return None;
                }
                continue;
            }
        };
        let (mut steps, mut nl, mut hit) = (0usize, 1usize, true);
        'it: while steps < nmax {
            let (lam, v) = eig2(&li.h);
            let mut step = V2::zeros();
            for j in 0..2 {
                if lam[j] - floor_g * n > 0.0 && lam[j] > 1e-3 * lam[1] {
                    let s = (v[(0, j)] * li.b.x + v[(1, j)] * li.b.y) / lam[j];
                    step.x -= v[(0, j)] * s;
                    step.y -= v[(1, j)] * s;
                }
            }
            let sn = step.norm();
            steps += 1;
            if sn < tol {
                hit = false;
                break;
            }
            let mut len = sn;
            if sn > 1.0 {
                step /= sn;
                len = 1.0;
            }
            loop {
                if nl >= 2 * nmax {
                    break 'it;
                }
                nl += 1;
                if let Some(l2) = linearize_at(&py[lu], pat, &t[lu], a, &(pl + step)) {
                    if l2.rms < li.rms {
                        pl += step;
                        li = l2;
                        break;
                    }
                }
                step *= 0.5;
                len *= 0.5;
                if len < tol {
                    hit = false;
                    break 'it;
                }
            }
        }
        *p = V2::new(unlvl(pl.x, lu), unlvl(pl.y, lu));
        if lu == 0 {
            count0(hit);
            last = Some(li);
        }
    }
    // (the linearization at the place found, of level 0: the last one accepted there)
    let li = match last {
        Some(li) => li,
        None => linearize_at(&py[0], pat, &t[0], a, p)?,
    };
    let (lam, v) = eig2(&li.h);
    let mut h = M2::zeros();
    for j in 0..2 {
        let s = (lam[j] - floor_g * n).max(0.0);
        let u = V2::new(v[(0, j)], v[(1, j)]);
        h += s * u * u.transpose();
    }
    Some(AlignOut { h, zncc: li.zncc, rms: li.rms })
}

/// (PHALIGNIT=n, PHALIGNTOL=px) the stop rule of the alignment's iterations: at most n steps (12), ended by the first
/// step shorter than the tolerance (0.01 px of the level). The rule makes the aligned position a discontinuous function
/// of its seed (one more or one less step moves it by up to the tolerance), which is where two runs that differ in the
/// last bit part; a small tolerance with a larger n makes it continuous to that tolerance. Read once; unset, the
/// values are the constants the code had.
pub fn stop() -> (usize, Real) {
    static V: std::sync::OnceLock<(usize, Real)> = std::sync::OnceLock::new();
    *V.get_or_init(|| {
        let n = crate::config::env("PHALIGNIT", 12.0);
        let t = crate::config::env("PHALIGNTOL", 0.01);
        (if n >= 1.0 { n as usize } else { 12 }, if t > 0.0 { t } else { 0.01 })
    })
}

/// (PHALNDBG=f, PHALNDBGN=n (3)) the frames f .. f+n-1 whose alignments are printed with every digit (track.rs,
/// lines ALNDBG); unset: none. Read once; the estimate never depends on it.
pub fn dbg(fid: i32) -> bool {
    static V: std::sync::OnceLock<(i32, i32)> = std::sync::OnceLock::new();
    let (f, n) = *V.get_or_init(|| match crate::config::env_str("PHALNDBG") {
        Some(v) => (crate::fmt::atof(&v) as i32, (crate::config::env("PHALNDBGN", 3.0) as i32).max(1)),
        None => (i32::MAX, 0),
    });
    n > 0 && fid >= f && fid - f < n
}

/// (PHSATMASK=v, 8-bit level, 0 = off) the level above which a sample is left out of the alignment cost, in the
/// square-root intensity units of the images (`PHGAMMA=1`: 8-bit value p is sqrt(257 p)): sqrt(257 v). None: off,
/// and every function of this file runs the code it ran before the switch existed. Read once.
pub fn sat_thr() -> Option<f64> {
    static V: std::sync::OnceLock<Option<f64>> = std::sync::OnceLock::new();
    *V.get_or_init(|| {
        let v = crate::config::env("PHSATMASK", 0.0) as f64;
        if v > 0.0 {
            Some((257.0 * v).sqrt())
        } else {
            None
        }
    })
}

/// `linearize_at` with the number of samples of the cost: the pattern's size, or with PHSATMASK the samples kept
/// (for a floor on the eigenvalues of `h` that scales with the number of samples)
pub fn linearize_at_n(im: &Img, pat: &Pattern, t: &[f32], a: &M2, pl: &V2) -> Option<(Lin, usize)> {
    if let Some(thr) = sat_thr() {
        return linearize_at_masked(im, pat, t, a, pl, thr);
    }
    linearize_at(im, pat, t, a, pl).map(|li| (li, pat.off.len()))
}

/// (PHSATMASK) the sums of `linearize_in` in double precision over the samples k of the n kept, those with
/// template value t < thr and image value i < thr (`s(k)` = (i, gx, gy, t)): the two means, the gradient means, the
/// gain, the normal equations, zncc and rms over them only. None when fewer than half the samples are kept or the
/// kept ones have no contrast (as `linearize_in`). Returned with the number kept.
fn lin_masked(n: usize, thr: f64, s: impl Fn(usize) -> (f64, f64, f64, f64)) -> Option<(Lin, usize)> {
    let keep = |v: &(f64, f64, f64, f64)| v.0 < thr && v.3 < thr;
    let (mut nk, mut mi, mut mt, mut mgx, mut mgy) = (0usize, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for k in 0..n {
        let v = s(k);
        if keep(&v) {
            nk += 1;
            mi += v.0;
            mgx += v.1;
            mgy += v.2;
            mt += v.3;
        }
    }
    if 2 * nk < n || nk == 0 {
        return None;
    }
    let nf = nk as f64;
    mi /= nf;
    mt /= nf;
    mgx /= nf;
    mgy /= nf;
    let (mut sii, mut sit, mut stt) = (0.0f64, 0.0f64, 0.0f64);
    for k in 0..n {
        let v = s(k);
        if keep(&v) {
            let (av, tv) = (v.0 - mi, v.3 - mt);
            sii += av * av;
            sit += av * tv;
            stt += tv * tv;
        }
    }
    if sii < 1e-3 * nf || stt < 1e-3 * nf {
        return None;
    }
    let al = (sit / sii).max(0.5).min(2.0); // gain of the target patch
    let (mut h00, mut h10, mut h11, mut b0, mut b1, mut rr) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for k in 0..n {
        let v = s(k);
        if keep(&v) {
            let r = al * (v.0 - mi) - (v.3 - mt);
            let (j0, j1) = (al * (v.1 - mgx), al * (v.2 - mgy));
            h00 += j0 * j0;
            h10 += j1 * j0;
            h11 += j1 * j1;
            b0 += j0 * r;
            b1 += j1 * r;
            rr += r * r;
        }
    }
    let lin = Lin {
        h: M2::new(h00 as Real, h10 as Real, h10 as Real, h11 as Real),
        b: V2::new(b0 as Real, b1 as Real),
        zncc: (sit / (sii * stt).sqrt()) as Real,
        rms: (rr / nf).sqrt() as Real,
    };
    Some((lin, nk))
}

/// (PHSATMASK) `linearize_at` with the saturated samples left out (`lin_masked`, threshold `thr` in image units);
/// the samples as `sample_scalar` takes them (the bits of the AVX2 form). Returned with the number kept.
pub fn linearize_at_masked(im: &Img, pat: &Pattern, t: &[f32], a: &M2, pl: &V2, thr: f64) -> Option<(Lin, usize)> {
    let n = pat.off.len();
    let t = &t[..n];
    let mut sm = [[0f32; 32]; 3];
    let mut big: Vec<f32> = Vec::new();
    let (iv, gx, gy): (&mut [f32], &mut [f32], &mut [f32]) = if n <= 32 {
        let [i, x, y] = &mut sm;
        (&mut i[..n], &mut x[..n], &mut y[..n])
    } else {
        big.resize(3 * n, 0.0);
        let (i, r) = big.split_at_mut(n);
        let (x, y) = r.split_at_mut(n);
        (i, x, y)
    };
    if !sample_scalar(im, pat, a, pl, 0, iv, gx, gy) {
        return None;
    }
    lin_masked(n, thr, |k| (iv[k] as f64, gx[k] as f64, gy[k] as f64, t[k] as f64))
}

/// (PHSATMASK) `linearize_xblur` with the saturated samples left out: a sample is kept when both smeared values
/// compared (template and image) are below `thr`. Returned with the number kept.
#[allow(clippy::too_many_arguments)]
pub fn linearize_xblur_masked(im: &Img, pat: &Pattern, tm: &[f32], m: i32, a: &M2, p: &V2, vt: &V2, vh: &V2, ns: usize, thr: f64) -> Option<(Lin, usize)> {
    let n = pat.off.len();
    let (mut iv, mut gx, mut gy, mut tv) = (vec![0.0f64; n], vec![0.0f64; n], vec![0.0f64; n], vec![0.0f64; n]);
    let ns = ns.max(1);
    for (k, o) in pat.off.iter().enumerate() {
        let (mut si, mut sx, mut sy, mut st) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
        for j in 0..ns {
            let s = if ns == 1 { 0.0 } else { j as Real / (ns - 1) as Real - 0.5 };
            st += patch_samp(tm, m, o.x + s * vt.x, o.y + s * vt.y)? as f64;
            let (qx, qy) = (p.x + a[(0, 0)] * o.x + a[(0, 1)] * o.y + s * vh.x, p.y + a[(1, 0)] * o.x + a[(1, 1)] * o.y + s * vh.y);
            if !im.inside(qx, qy) {
                return None;
            }
            let (v, dx, dy) = im.samp(qx, qy);
            si += v as f64;
            sx += dx as f64;
            sy += dy as f64;
        }
        let f = 1.0 / ns as f64;
        iv[k] = si * f;
        gx[k] = sx * f;
        gy[k] = sy * f;
        tv[k] = st * f;
    }
    lin_masked(n, thr, |k| (iv[k], gx[k], gy[k], tv[k]))
}

/// (PHSATMASK) the Gauss-Newton step of `align` / `align_xblur` from a linearization over nk samples: along the
/// eigenvectors of h whose eigenvalue exceeds the floor `floor_g` nk, at most 1 px long
fn masked_step(li: &Lin, nk: usize, floor_g: Real) -> (V2, Real) {
    let n = nk as Real;
    let (lam, v) = eig2(&li.h); // ascending
    let mut step = V2::zeros();
    for j in 0..2 {
        if lam[j] - floor_g * n > 0.0 && lam[j] > 1e-3 * lam[1] {
            let s = (v[(0, j)] * li.b.x + v[(1, j)] * li.b.y) / lam[j];
            step.x -= v[(0, j)] * s;
            step.y -= v[(1, j)] * s;
        }
    }
    let sn = (step.x * step.x + step.y * step.y).sqrt();
    if sn > 1.0 {
        step.x /= sn;
        step.y /= sn;
    }
    (step, sn)
}

/// (PHSATMASK) the result of `align` / `align_xblur` from the final linearization over nk samples (floor `floor_g` nk)
fn masked_out(li: &Lin, nk: usize, floor_g: Real) -> AlignOut {
    let n = nk as Real;
    let (lam, v) = eig2(&li.h);
    let mut h = M2::zeros();
    for j in 0..2 {
        let s = (lam[j] - floor_g * n).max(0.0);
        let (sv0, sv1) = (s * v[(0, j)], s * v[(1, j)]);
        h[(0, 0)] += sv0 * v[(0, j)];
        h[(1, 0)] += sv1 * v[(0, j)];
        h[(0, 1)] += sv0 * v[(1, j)];
        h[(1, 1)] += sv1 * v[(1, j)];
    }
    AlignOut { h, zncc: li.zncc, rms: li.rms }
}

/// (PHSATMASK) `align` with the saturated samples left out at every level (`linearize_at_masked`); the floor of
/// the eigenvalues is `floor_g` times the number of samples kept in each linearization
#[allow(clippy::too_many_arguments)]
pub fn align_masked(py: &[Img], pat: &Pattern, t: &[Vec<f32>], a: &M2, p: &mut V2, max_level: i32, floor_g: Real, thr: f64) -> Option<AlignOut> {
    let mut l = max_level.min(py.len() as i32 - 1);
    while l >= 0 {
        let lu = l as usize;
        l -= 1;
        if t[lu].is_empty() {
            continue;
        }
        let mut pl = V2::new(lvl(p.x, lu), lvl(p.y, lu));
        let mut ok = true;
        for _ in 0..stop().0 {
            let (li, nk) = match linearize_at_masked(&py[lu], pat, &t[lu], a, &pl, thr) {
                Some(x) => x,
                None => {
                    ok = false;
                    break;
                }
            };
            let (step, sn) = masked_step(&li, nk, floor_g);
            pl += step;
            if sn < stop().1 {
                break;
            }
        }
        if !ok {
            if lu == 0 {
                return None;
            }
            continue;
        }
        *p = V2::new(unlvl(pl.x, lu), unlvl(pl.y, lu));
    }
    let (li, nk) = linearize_at_masked(&py[0], pat, &t[0], a, p, thr)?;
    Some(masked_out(&li, nk, floor_g))
}

/// (PHSATMASK) `align_xblur` with the saturated samples left out (`linearize_xblur_masked`); floor as `align_masked`
#[allow(clippy::too_many_arguments)]
pub fn align_xblur_masked(im: &Img, pat: &Pattern, tm: &[f32], m: i32, a: &M2, p: &mut V2, vt: &V2, vh: &V2, ns: usize, floor_g: Real, thr: f64) -> Option<AlignOut> {
    let mut pl = *p;
    for _ in 0..stop().0 {
        let (li, nk) = linearize_xblur_masked(im, pat, tm, m, a, &pl, vt, vh, ns, thr)?;
        let (step, sn) = masked_step(&li, nk, floor_g);
        pl += step;
        if sn < stop().1 {
            break;
        }
    }
    let (li, nk) = linearize_xblur_masked(im, pat, tm, m, a, &pl, vt, vh, ns, thr)?;
    *p = pl;
    Some(masked_out(&li, nk, floor_g))
}

/// `sqrtInfo`: symmetric square root of the information H / sig_i^2, the position sigma floored at min_sig pixels
pub fn sqrt_info(h: &M2, sig_i: Real, min_sig: Real) -> M2 {
    let (lam, v) = eig2(h);
    let mut w = M2::zeros();
    for j in 0..2 {
        let mut s = lam[j].max(0.0).sqrt() / sig_i;
        s = s.min(1.0 / min_sig);
        let (sv0, sv1) = (s * v[(0, j)], s * v[(1, j)]);
        w[(0, 0)] += sv0 * v[(0, j)];
        w[(1, 0)] += sv1 * v[(0, j)];
        w[(0, 1)] += sv0 * v[(1, j)];
        w[(1, 1)] += sv1 * v[(1, j)];
    }
    w
}

/// (PHW2) The relative square-root information of an alignment: with `sqrt_info` = V diag(s_j) V' (s_j <= 1 /
/// min_sig), rho_j = min(1, s_j min_sig) and F = V diag(rho_j) V' (symmetric, eigenvalues in [0, 1]); returned with
/// (rho of the weak direction, rho of the strong one). A patch at the floor in both directions has F = the identity
/// (returned exactly as such); an edge has rho = 0 along itself.
pub fn w2_rel(h: &M2, sig_i: Real, min_sig: Real) -> (M2, [Real; 2]) {
    let (lam, v) = eig2(h); // ascending
    let mut rho = [0.0 as Real; 2];
    for j in 0..2 {
        let s = (lam[j].max(0.0).sqrt() / sig_i).min(1.0 / min_sig);
        rho[j] = (s * min_sig).min(1.0);
    }
    if rho[0] >= 1.0 && rho[1] >= 1.0 {
        return (M2::identity(), rho);
    }
    let mut f = M2::zeros();
    for j in 0..2 {
        let (sv0, sv1) = (rho[j] * v[(0, j)], rho[j] * v[(1, j)]);
        f[(0, 0)] += sv0 * v[(0, j)];
        f[(1, 0)] += sv1 * v[(0, j)];
        f[(0, 1)] += sv0 * v[(1, j)];
        f[(1, 1)] += sv1 * v[(1, j)];
    }
    (f, [rho[0].min(rho[1]), rho[0].max(rho[1])])
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn eig2_decomposes() {
        for h in [M2::new(3.0, 1.0, 1.0, 2.0), M2::new(1e-9, 2e-9, 2e-9, 5.0), M2::new(4.0, 0.0, 0.0, 1.0), M2::new(0.0, 0.0, 0.0, 0.0), M2::new(2.0, -2.0, -2.0, 2.0)] {
            let (lam, v) = eig2(&h);
            assert!(lam[0] <= lam[1]);
            let d = M2::new(lam[0], 0.0, 0.0, lam[1]);
            assert!((v * d * v.transpose() - h).norm() < crate::tol(1e-12) * (1.0 + h.norm()));
            assert!((v.transpose() * v - M2::identity()).norm() < crate::tol(1e-12));
        }
    }
    /// the samples of a patch: the AVX2 form gives the bits of the scalar one
    #[test]
    fn samples_are_the_same_with_avx2() {
        if !crate::mat::simd() {
            return;
        }
        let (w, h) = (97usize, 61usize);
        let mut s = 5u64;
        let mut rnd = || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((s >> 11) as Real) / ((1u64 << 53) as Real)
        };
        let im = Img { w, h, d: (0..w * h).map(|_| (255.0 * rnd()) as f32).collect() };
        for r in [1, 2, 3] {
            let mut pat = Pattern::default();
            pat.set(r);
            let n = pat.off.len();
            for _ in 0..2000 {
                let a = M2::new(0.7 + 0.6 * rnd(), 0.4 * rnd() - 0.2, 0.4 * rnd() - 0.2, 0.7 + 0.6 * rnd());
                let pl = V2::new(w as Real * rnd(), h as Real * rnd());
                let (mut i0, mut x0, mut y0) = (vec![0f32; n], vec![0f32; n], vec![0f32; n]);
                let (mut i1, mut x1, mut y1) = (vec![0f32; n], vec![0f32; n], vec![0f32; n]);
                let ok0 = sample_scalar(&im, &pat, &a, &pl, 0, &mut i0, &mut x0, &mut y0);
                let ok1 = unsafe { sample_avx2(&im, &pat, &a, &pl, &mut i1, &mut x1, &mut y1) };
                assert_eq!(ok0, ok1);
                if ok0 {
                    let bits = |v: &[f32]| v.iter().map(|x| x.to_bits()).collect::<Vec<u32>>();
                    assert_eq!((bits(&i0), bits(&x0), bits(&y0)), (bits(&i1), bits(&x1), bits(&y1)));
                }
            }
        }
    }
    /// the linearization of a patch: the vector form agrees with the scalar one to rounding
    #[test]
    fn linearization_sums_agree() {
        if !crate::mat::simd() {
            return;
        }
        let mut s = 11u64;
        let mut rnd = || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((s >> 11) as Real) / ((1u64 << 53) as Real)
        };
        for n in [9usize, 25, 49] {
            for _ in 0..500 {
                let iv: Vec<f32> = (0..n).map(|_| (100.0 + 50.0 * rnd()) as f32).collect();
                let t: Vec<f32> = iv.iter().map(|x| (1.2 * *x as Real + 4.0 * rnd()) as f32).collect();
                let gx: Vec<f32> = (0..n).map(|_| (20.0 * rnd() - 10.0) as f32).collect();
                let gy: Vec<f32> = (0..n).map(|_| (20.0 * rnd() - 10.0) as f32).collect();
                let a = unsafe { lin_sums_avx2(&iv, &gx, &gy, &t) }.unwrap();
                // the scalar sums, as `linearize_in` makes them
                let nf = n as Real;
                let mean = |v: &[f32]| v.iter().map(|x| *x as Real).sum::<Real>() / nf;
                let (mi, mt, m0, m1) = (mean(&iv), mean(&t), mean(&gx), mean(&gy));
                let (mut sii, mut sit, mut stt) = (0.0, 0.0, 0.0);
                for k in 0..n {
                    let (av, tv) = (iv[k] as Real - mi, t[k] as Real - mt);
                    sii += av * av;
                    sit += av * tv;
                    stt += tv * tv;
                }
                let al = (sit / sii).max(0.5).min(2.0);
                let (mut h, mut b, mut rr) = (M2::zeros(), V2::zeros(), 0.0);
                for k in 0..n {
                    let r = al * (iv[k] as Real - mi) - (t[k] as Real - mt);
                    let (j0, j1) = (al * (gx[k] as Real - m0), al * (gy[k] as Real - m1));
                    h += M2::new(j0 * j0, j1 * j0, j1 * j0, j1 * j1);
                    b += V2::new(j0 * r, j1 * r);
                    rr += r * r;
                }
                assert!((a.h - h).norm() < crate::tol(1e-11) * h.norm() && (a.b - b).norm() < crate::tol(1e-10) * (1.0 + b.norm()));
                assert!((a.zncc - sit / (sii * stt).sqrt()).abs() < crate::tol(1e-12) && (a.rms - (rr / nf).sqrt()).abs() < crate::tol(1e-9) * (1.0 + a.rms));
            }
        }
    }
    /// (PHW2) a patch well conditioned in both directions: F is the identity, exactly, and an observation weighted
    /// with M = A F A^-1 (any A) has the residual of the scalar weight; the observation without a matrix (what the
    /// front end gives it, track.rs `w2`) has it to the bit
    #[test]
    fn w2_identity_when_well_conditioned() {
        let h = M2::new(5.0e4, 1.0e3, 1.0e3, 3.0e4);
        let (f, rho) = w2_rel(&h, 10.0, 0.3);
        assert_eq!(rho, [1.0, 1.0]);
        assert!(f == M2::identity());
        let a = M2::new(1.7, 0.2, -0.3, 1.4);
        let m = a * f * a.try_inverse().unwrap();
        let d = crate::mat::V2::new(0.37, -1.21);
        let mut o = crate::points::Ob { id: 1, cam: 0, z: d, w: 1.3, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf: crate::timing::NORS, fid: -1, wm: None };
        assert!(o.wres(d) == 1.3 * d);
        o.wm = Some(m);
        assert!((o.wres(d) - 1.3 * d).norm() < crate::tol(1e-14));
        // one direction just below the floor: rho = s min there, 1 across
        let (f, rho) = w2_rel(&M2::new(4.0e4, 0.0, 0.0, 400.0), 10.0, 0.3);
        assert!((rho[0] - 0.6).abs() < crate::tol(1e-14) && rho[1] == 1.0);
        assert!((f - M2::new(1.0, 0.0, 0.0, 0.6)).norm() < crate::tol(1e-14));
    }
    /// (PHW2) a straight edge: after the alignment the patch has no information along the edge (the gradient noise
    /// floor removes it), so rho is about 0 along it and 1 across, and F is the projector across the edge
    #[test]
    fn w2_edge_weak_along_the_edge() {
        let ang: Real = 0.5; // the edge's normal at 0.5 rad from the x axis
        let nrm = crate::mat::V2::new(ang.cos(), ang.sin());
        let mk = |s: Real| {
            let (w, h) = (64usize, 48usize);
            let mut d = vec![0f32; w * h];
            for y in 0..h {
                for x in 0..w {
                    let t = (x as Real - 31.0) * nrm.x + (y as Real - 23.0) * nrm.y - s;
                    d[y * w + x] = (60.0 + 50.0 * (t / 1.5).tanh()) as f32;
                }
            }
            super::super::img::pyramid(Img { w, h, d }, 2)
        };
        // the second image: the edge moved by 0.4 px across itself
        let (a, b) = (mk(0.0), mk(0.4));
        let mut pat = Pattern::default();
        pat.set(2);
        let u = crate::mat::V2::new(31.0, 23.0);
        let t = make_template(&a, &pat, &u).unwrap();
        let mut p = u;
        let out = align(&b, &pat, &t, &M2::identity(), &mut p, 0, 4.0).unwrap();
        assert!(out.zncc > 0.99);
        // moved across the edge by 0.4 (along it: no information, anywhere on the line)
        assert!(((p - u).dot(&nrm) - 0.4).abs() < 0.05, "{:?}", p - u);
        let (f, rho) = w2_rel(&out.h, 10.0, 0.3);
        assert!(rho[0] < 0.05 && rho[1] == 1.0, "rho {:?}, H {}", rho, out.h);
        let along = crate::mat::V2::new(-nrm.y, nrm.x);
        // (the eigenvector of the sampled patch is within a degree or two of the edge's normal)
        assert!((f * along).norm() < 0.05 && (f * nrm - nrm).norm() < 0.05, "F {}", f);
    }
    #[test]
    fn aligns_a_shifted_blob() {
        // a smooth blob, the second image shifted by (0.6, -0.4)
        let mk = |sx: Real, sy: Real| {
            let (w, h) = (64usize, 48usize);
            let mut d = vec![0f32; w * h];
            for y in 0..h {
                for x in 0..w {
                    let (dx, dy) = (x as Real - 30.0 - sx, y as Real - 22.0 - sy);
                    d[y * w + x] = (100.0 * (-(dx * dx + 0.6 * dy * dy + 0.3 * dx * dy) / 30.0).exp() + 20.0) as f32;
                }
            }
            super::super::img::pyramid(Img { w, h, d }, 2)
        };
        let (a, b) = (mk(0.0, 0.0), mk(0.6, -0.4));
        let mut pat = Pattern::default();
        pat.set(2);
        let u = V2::new(27.0, 20.0);
        let t = make_template(&a, &pat, &u).unwrap();
        let mut p = u;
        let out = align(&b, &pat, &t, &M2::identity(), &mut p, 2, 0.0).unwrap();
        assert!(out.zncc > 0.99);
        assert!((p - u - V2::new(0.6, -0.4)).norm() < 0.05, "{:?}", p - u);
    }
    /// (PHXBLUR) a texture smeared with two different kernels (host: 4 px along x, target: 4 px along a
    /// diagonal, shifted by (0.6, -0.4)) is aligned by the cross-blurred cost without bias (below 0.02 px with the
    /// kernels sampled every 0.25 px), from a start 1 px off; printed: the plain alignment of the same pair (0.127
    /// px off when written) and the error with 3 / 5 / 17 samples (0.062 / 0.037 / 0.016 px: the sampling of the
    /// kernel, then the bilinear interpolation)
    #[test]
    fn xblur_aligns_without_bias() {
        let tex = |x: Real, y: Real| -> Real {
            let bl = [(30.0, 22.0, 3.0, 90.0), (34.5, 19.0, 1.8, -60.0), (27.0, 25.5, 2.2, 70.0), (33.0, 27.0, 1.5, 50.0), (26.0, 18.5, 2.5, -40.0)];
            let mut v = 60.0;
            for (cx, cy, s, a) in bl {
                let (dx, dy) = (x - cx, y - cy);
                v += a * (-(dx * dx + dy * dy) / (2.0 * s * s)).exp();
            }
            v
        };
        let mk = |sx: Real, sy: Real, k: V2| {
            let (w, h) = (64usize, 48usize);
            let mut d = vec![0f32; w * h];
            let nf = 41;
            for y in 0..h {
                for x in 0..w {
                    let mut acc = 0.0;
                    for j in 0..nf {
                        let s = j as Real / (nf - 1) as Real - 0.5;
                        acc += tex(x as Real - sx + s * k.x, y as Real - sy + s * k.y);
                    }
                    d[y * w + x] = (acc / nf as Real) as f32;
                }
            }
            Img { w, h, d }
        };
        let (kh, kt) = (V2::new(4.0, 0.0), V2::new(2.83, 2.83));
        let shift = V2::new(0.6, -0.4);
        let (a, b) = (mk(0.0, 0.0, kh), mk(shift.x, shift.y, kt));
        let mut pat = Pattern::default();
        pat.set(2);
        let u = V2::new(30.0, 22.0);
        let pa = super::super::img::pyramid(Img { w: a.w, h: a.h, d: a.d.clone() }, 0);
        let pb = super::super::img::pyramid(Img { w: b.w, h: b.h, d: b.d.clone() }, 0);
        let t = make_template(&pa, &pat, &u).unwrap();
        let tm = make_patch(&a, &u, 2 + 5).unwrap();
        let start = u + shift + V2::new(0.7, 0.7);
        let mut p0 = start;
        let plain = align(&pb, &pat, &t, &M2::identity(), &mut p0, 0, 0.0);
        let mut p1 = start;
        let out = align_xblur(&b, &pat, &tm, 2 + 5, &M2::identity(), &mut p1, &kt, &kh, 17, 0.0).expect("aligned");
        for ns in [3usize, 5, 17] {
            let mut pq = start;
            let oq = align_xblur(&b, &pat, &tm, 2 + 5, &M2::identity(), &mut pq, &kt, &kh, ns, 0.0);
            eprintln!("xblur test: {} samples: error {} zncc {:?}", ns, (pq - u - shift).norm(), oq.map(|o| o.zncc));
        }
        eprintln!("xblur test: plain error {:?} (zncc {:?}), cross-blurred error {} (zncc {})", plain.map(|_| (p0 - u - shift).norm()), plain.map(|o| o.zncc), (p1 - u - shift).norm(), out.zncc);
        assert!(out.zncc > 0.99, "zncc {}", out.zncc);
        assert!((p1 - u - shift).norm() < 0.02, "cross-blurred error {:?}", p1 - u - shift);
        // (PHXBLUR=2) the same pair with the extra segments of the smallest common blur: matched in the second
        // moments only (a segment kernel is not Gaussian), so a small bias is allowed
        let (et, ei) = xblur_extra(&kh, &kt);
        let mut p2 = start;
        let out2 = align_xblur(&b, &pat, &tm, 2 + 5, &M2::identity(), &mut p2, &et, &ei, 17, 0.0).expect("aligned (mode 2)");
        eprintln!("xblur test: mode 2: extras template {} image {} px, error {} (zncc {})", et.norm(), ei.norm(), (p2 - u - shift).norm(), out2.zncc);
        assert!(out2.zncc > 0.98, "zncc {}", out2.zncc);
        assert!((p2 - u - shift).norm() < 0.1, "mode-2 error {:?}", p2 - u - shift);
        // (PHXBLUR=3) the same pair with the extra segments of the linear common blur
        let (et, ei) = xblur_linear(&kh, &kt, 1.0);
        let mut p3 = start;
        let out3 = align_xblur(&b, &pat, &tm, 2 + 5, &M2::identity(), &mut p3, &et, &ei, 17, 0.0).expect("aligned (mode 3)");
        eprintln!("xblur test: mode 3: extras template {} image {} px, error {} (zncc {})", et.norm(), ei.norm(), (p3 - u - shift).norm(), out3.zncc);
        assert!(out3.zncc > 0.98, "zncc {}", out3.zncc);
        assert!((p3 - u - shift).norm() < 0.1, "mode-3 error {:?}", p3 - u - shift);
    }
    /// (PHSATMASK) with no sample at or above the threshold, the masked linearizations (plain and cross-blurred) are
    /// the unmasked ones to rounding (the plain one may be summed by `lin_sums_avx2`, in another order)
    #[test]
    fn satmask_without_saturation_is_the_plain_cost() {
        let thr = (257.0f64 * 235.0).sqrt();
        let (w, h) = (64usize, 48usize);
        let mut d = vec![0f32; w * h];
        for y in 0..h {
            for x in 0..w {
                let (dx, dy) = (x as Real - 30.0, y as Real - 22.0);
                d[y * w + x] = (100.0 * (-(dx * dx + 0.6 * dy * dy + 0.3 * dx * dy) / 30.0).exp() + 20.0 + 15.0 * (0.7 * x as Real).sin() * (0.5 * y as Real).cos()) as f32;
            }
        }
        let im = Img { w, h, d };
        assert!(im.d.iter().all(|v| (*v as f64) < thr));
        let py = super::super::img::pyramid(Img { w, h, d: im.d.clone() }, 0);
        let mut pat = Pattern::default();
        pat.set(2);
        let close = |x: &Lin, y: &Lin| {
            let tl = crate::tol(1e-9);
            (x.h - y.h).norm() <= tl * (1.0 + y.h.norm()) && (x.b - y.b).norm() <= tl * (1.0 + y.b.norm()) && (x.zncc - y.zncc).abs() <= tl && (x.rms - y.rms).abs() <= tl * (1.0 + y.rms)
        };
        let a = M2::new(1.05, 0.1, -0.05, 0.95);
        let (vt, vh) = (V2::new(1.5, 0.5), V2::new(-0.5, 2.0));
        let mut nt = 0;
        for u in [V2::new(27.0, 20.0), V2::new(30.0, 22.0), V2::new(33.0, 25.0), V2::new(24.0, 18.0)] {
            let t = make_template(&py, &pat, &u).unwrap();
            let tm = make_patch(&im, &u, 2 + 5).unwrap();
            for d in [V2::new(0.0, 0.0), V2::new(0.37, -0.21), V2::new(-0.8, 0.45)] {
                let p = u + d;
                let l0 = linearize_at(&im, &pat, &t[0], &a, &p).unwrap();
                let (l1, nk) = linearize_at_masked(&im, &pat, &t[0], &a, &p, thr).unwrap();
                assert_eq!(nk, 25);
                assert!(close(&l1, &l0), "plain: {:?} vs {:?}", l1, l0);
                for ns in [1usize, 5] {
                    let x0 = linearize_xblur(&im, &pat, &tm, 2 + 5, &a, &p, &vt, &vh, ns).unwrap();
                    let (x1, nk) = linearize_xblur_masked(&im, &pat, &tm, 2 + 5, &a, &p, &vt, &vh, ns, thr).unwrap();
                    assert_eq!(nk, 25);
                    assert!(close(&x1, &x0), "xblur: {:?} vs {:?}", x1, x0);
                }
                nt += 1;
            }
        }
        assert_eq!(nt, 12);
    }
    /// (PHSATMASK) a bright blob clipped in the target only (target = min(2 I, 255) in 8-bit units, sqrt(257 .) as
    /// the front end loads it; the host unclipped), a patch on the blob's flank with part of it in the clipped
    /// area, the target shifted by (0.6, -0.4): the plain alignment is pulled off (0.3 px when written), the masked
    /// one (v = 235) lands on the shift (0.004 px; the rest is the bilinear interpolation of a non-linear image)
    #[test]
    fn satmask_removes_the_clipping_bias() {
        let tex = |x: Real, y: Real| -> Real {
            let bl = [(30.0, 22.0, 4.0, 110.0), (36.0, 25.0, 2.0, -20.0), (25.0, 27.0, 2.5, 25.0), (34.0, 17.0, 2.0, 30.0)];
            let mut v = 30.0;
            for (cx, cy, s, a) in bl {
                let (dx, dy) = (x - cx, y - cy);
                v += a * (-(dx * dx + dy * dy) / (2.0 * s * s)).exp();
            }
            v
        };
        let mk = |sx: Real, sy: Real, k: Real| {
            let (w, h) = (64usize, 48usize);
            let mut d = vec![0f32; w * h];
            for y in 0..h {
                for x in 0..w {
                    let i8 = (k * tex(x as Real - sx, y as Real - sy)).min(255.0);
                    d[y * w + x] = (257.0 * i8).sqrt() as f32;
                }
            }
            super::super::img::pyramid(Img { w, h, d }, 0)
        };
        let shift = V2::new(0.6, -0.4);
        let (a, b) = (mk(0.0, 0.0, 1.0), mk(shift.x, shift.y, 2.0));
        let thr = (257.0f64 * 235.0).sqrt();
        let mut pat = Pattern::default();
        pat.set(2);
        let u = V2::new(27.0, 19.0);
        let t = make_template(&a, &pat, &u).unwrap();
        // part of the patch is clipped in the target at the true place, none of the template
        let clipped = pat.off.iter().filter(|o| b[0].d[(u.y + o.y + shift.y).round() as usize * b[0].w + (u.x + o.x + shift.x).round() as usize] as f64 >= (257.0f64 * 255.0).sqrt() - 1e-3).count();
        assert!(clipped >= 3 && t[0].iter().all(|v| (*v as f64) < thr), "clipped {}", clipped);
        let mut p0 = u;
        let plain = align(&b, &pat, &t, &M2::identity(), &mut p0, 0, 0.0).expect("plain alignment");
        let mut p1 = u;
        let out = align_masked(&b, &pat, &t, &M2::identity(), &mut p1, 0, 0.0, thr).expect("masked alignment");
        let (_, nk) = linearize_at_masked(&b[0], &pat, &t[0], &M2::identity(), &p1, thr).unwrap();
        eprintln!("satmask test: {} samples clipped, plain error {} (zncc {}), masked error {} (zncc {}, {} samples kept)", clipped, (p0 - u - shift).norm(), plain.zncc, (p1 - u - shift).norm(), out.zncc, nk);
        assert!((p0 - u - shift).norm() > 0.05, "plain error {:?}", p0 - u - shift);
        assert!((p1 - u - shift).norm() < 0.02, "masked error {:?}", p1 - u - shift);
        // the cross-blurred alignment with no smear is the plain cost: the same with the mask
        let tm = make_patch(&a[0], &u, 2 + 5).unwrap();
        let mut p2 = u;
        align_xblur_masked(&b[0], &pat, &tm, 2 + 5, &M2::identity(), &mut p2, &V2::zeros(), &V2::zeros(), 1, 0.0, thr).expect("masked cross-blurred alignment");
        assert!((p2 - u - shift).norm() < 0.02, "masked cross-blurred error {:?}", p2 - u - shift);
    }
    /// (PHSATMASK) more than half of the patch at or above the threshold: no linearization (as a patch off the image)
    #[test]
    fn satmask_mostly_saturated_patch_has_no_linearization() {
        let thr = (257.0f64 * 235.0).sqrt();
        let (w, h) = (40usize, 30usize);
        let mut d = vec![0f32; w * h];
        for y in 0..h {
            for x in 0..w {
                // columns x <= 20 at 8-bit 250 (above the threshold), the rest a textured darker area
                d[y * w + x] = if x <= 20 { (257.0f64 * 250.0).sqrt() as f32 } else { (100.0 + 30.0 * (0.9 * y as Real).sin() + 5.0 * x as Real) as f32 };
            }
        }
        let im = Img { w, h, d };
        let py = super::super::img::pyramid(Img { w, h, d: im.d.clone() }, 0);
        let mut pat = Pattern::default();
        pat.set(2);
        // 3 of the 5 columns bright: 15 of 25 samples left out, 10 kept (< 13)
        let u = V2::new(20.0, 15.0);
        let t = make_template(&py, &pat, &u).unwrap();
        let p = V2::new(20.2, 15.1);
        assert!(linearize_at(&im, &pat, &t[0], &M2::identity(), &p).is_some());
        assert!(linearize_at_masked(&im, &pat, &t[0], &M2::identity(), &p, thr).is_none());
        let mut pq = p;
        assert!(align_masked(&py, &pat, &t, &M2::identity(), &mut pq, 0, 0.0, thr).is_none());
        // (the smears along the bright columns, so that the template's column 20 stays bright)
        let tm = make_patch(&im, &u, 2 + 5).unwrap();
        assert!(linearize_xblur(&im, &pat, &tm, 2 + 5, &M2::identity(), &p, &V2::new(0.0, 1.0), &V2::new(0.0, 1.0), 3).is_some());
        assert!(linearize_xblur_masked(&im, &pat, &tm, 2 + 5, &M2::identity(), &p, &V2::new(0.0, 1.0), &V2::new(0.0, 1.0), 3, thr).is_none());
        // two bright columns: 10 left out, 15 kept, a linearization
        let u2 = V2::new(21.0, 15.0);
        let t2 = make_template(&py, &pat, &u2).unwrap();
        let (_, nk) = linearize_at_masked(&im, &pat, &t2[0], &M2::identity(), &u2, thr).unwrap();
        assert_eq!(nk, 15);
    }
    /// (PHXBLUR=2) the extra segments: the brief's examples, and for random pairs A + et et^T/12 = B + ei ei^T/12,
    /// that common matrix dominates A and B with trace at most tr(A + B), and swapping host and target swaps them
    #[test]
    fn xblur_extra_smallest_common_blur() {
        let oo = |v: &V2| v * v.transpose() / 12.0;
        let close = |x: &V2, y: &V2| (oo(x) - oo(y)).norm() < crate::tol(1e-12) * (1.0 + oo(y).norm());
        // parallel 3 (host) and 4 (target), along a direction
        let u = V2::new(0.6, 0.8);
        let (et, ei) = xblur_extra(&(3.0 * u), &(4.0 * u));
        assert!((et.norm() - (7.0 as Real).sqrt()).abs() < crate::tol(1e-12) && et.dot(&u).abs() > et.norm() * (1.0 - crate::tol(1e-12)), "{:?}", et);
        assert!(ei.norm() < crate::tol(1e-7), "{:?}", ei);
        let (et, ei) = xblur_extra(&(4.0 * u), &(3.0 * u));
        assert!((ei.norm() - (7.0 as Real).sqrt()).abs() < crate::tol(1e-12) && ei.dot(&u).abs() > ei.norm() * (1.0 - crate::tol(1e-12)), "{:?}", ei);
        assert!(et.norm() < crate::tol(1e-7), "{:?}", et);
        // perpendicular: the template takes the target's segment, the image the host's
        let (vh, vt) = (V2::new(3.0, -1.0), V2::new(0.5, 1.5));
        let (et, ei) = xblur_extra(&vh, &vt);
        assert!(close(&et, &vt) && close(&ei, &vh), "{:?} {:?}", et, ei);
        // equal and opposite segments: nothing to add
        for vt in [vh, -vh] {
            let (et, ei) = xblur_extra(&vh, &vt);
            assert!(et.norm() == 0.0 && ei.norm() == 0.0, "{:?} {:?}", et, ei);
        }
        let mut s = 11u64;
        let mut rnd = || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((s >> 11) as Real) / ((1u64 << 53) as Real) * 2.0 - 1.0
        };
        for k in 0..2000 {
            let sc = if k % 3 == 0 { 0.3 } else { 6.0 };
            let (vh, vt) = (V2::new(sc * rnd(), sc * rnd()), V2::new(6.0 * rnd(), 6.0 * rnd()));
            let (a, b) = (oo(&vh), oo(&vt));
            let (et, ei) = xblur_extra(&vh, &vt);
            let (d1, d2) = (a + oo(&et), b + oo(&ei));
            let sz = 1.0 + a.norm() + b.norm();
            assert!((d1 - d2).norm() < crate::tol(1e-12) * sz, "{:?} {:?}: {} {}", vh, vt, d1, d2);
            let d = 0.5 * (d1 + d2);
            for e in [d - a, d - b] {
                let (lam, _) = eig2(&e);
                assert!(lam[0] > -crate::tol(1e-12) * sz, "not dominating: {:?} {:?} {:?}", vh, vt, lam);
            }
            assert!(d.trace() <= (a + b).trace() + crate::tol(1e-12) * sz);
            // least trace: tr D = tr B + tr (A - B)_+ = (tr A + tr B + the nuclear norm of A - B) / 2
            let (lam, _) = eig2(&(a - b));
            assert!((d.trace() - 0.5 * (a.trace() + b.trace() + lam[0].abs() + lam[1].abs())).abs() < crate::tol(1e-12) * sz);
            let (et2, ei2) = xblur_extra(&vt, &vh);
            assert!(close(&et2, &ei) && close(&ei2, &et), "swap: {:?} {:?}", vh, vt);
        }
    }
    /// (PHXBLUR=3) the extra segments of the linear common blur: parallel 3 and 4, equal, one zero, perpendicular of
    /// equal length; t and -t give the same extras up to sign; with k = 1, h + et = t' + ei (t' the flipped t)
    #[test]
    fn xblur_linear_common_blur() {
        let tl = crate::tol(1e-12);
        let u = V2::new(0.6, 0.8);
        // parallel 3 (template) and 4 (image): 1 px along u on the template, nothing on the image
        for sg in [1.0, -1.0] {
            let (et, ei) = xblur_linear(&(3.0 * u), &(sg * 4.0 * u), 1.0);
            assert!((et.norm() - 1.0).abs() < tl && et.dot(&u).abs() > et.norm() * (1.0 - tl), "{:?}", et);
            assert!(ei.norm() < tl, "{:?}", ei);
            let (et, ei) = xblur_linear(&(4.0 * u), &(sg * 3.0 * u), 1.0);
            assert!((ei.norm() - 1.0).abs() < tl && ei.dot(&u).abs() > ei.norm() * (1.0 - tl), "{:?}", ei);
            assert!(et.norm() < tl, "{:?}", et);
        }
        // equal (and opposite) segments: nothing to add
        let vh = V2::new(3.0, -1.0);
        for vt in [vh, -vh] {
            let (et, ei) = xblur_linear(&vh, &vt, 1.0);
            assert!(et.norm() < tl && ei.norm() < tl, "{:?} {:?}", et, ei);
        }
        // one segment zero: the other patch takes the whole non-zero one (as mode 1)
        let (et, ei) = xblur_linear(&V2::zeros(), &vh, 1.0);
        assert!((et - vh).norm() == 0.0 && ei.norm() == 0.0, "{:?} {:?}", et, ei);
        let (et, ei) = xblur_linear(&vh, &V2::zeros(), 1.0);
        assert!(et.norm() == 0.0 && (ei - vh).norm() == 0.0, "{:?} {:?}", et, ei);
        // perpendicular, equal length L: both extras L / sqrt(2), perpendicular to the bisector at 45 degrees
        let (l, w) = (2.5 as Real, V2::new(-0.8, 0.6));
        let (et, ei) = xblur_linear(&(l * u), &(l * w), 1.0);
        let b = (u + w).normalize();
        for e in [et, ei] {
            assert!((e.norm() - l / (2.0 as Real).sqrt()).abs() < tl && e.dot(&b).abs() < tl, "{:?}", e);
        }
        // k scales both extras
        let (et5, ei5) = xblur_linear(&(l * u), &(l * w), 0.5);
        assert!((et5 - 0.5 * et).norm() < tl && (ei5 - 0.5 * ei).norm() < tl);
        let mut s = 7u64;
        let mut rnd = || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((s >> 11) as Real) / ((1u64 << 53) as Real) * 2.0 - 1.0
        };
        for k in 0..2000 {
            let sc = if k % 3 == 0 { 0.3 } else { 6.0 };
            let (vh, vt) = (V2::new(sc * rnd(), sc * rnd()), V2::new(6.0 * rnd(), 6.0 * rnd()));
            if vh.dot(&vt) == 0.0 {
                continue;
            }
            let sz = 1.0 + vh.norm() + vt.norm();
            let (et, ei) = xblur_linear(&vh, &vt, 1.0);
            // sign flip: t and -t give the same extras up to sign
            let (et2, ei2) = xblur_linear(&vh, &(-vt), 1.0);
            assert!((et2 - et).norm().min((et2 + et).norm()) < tl * sz && (ei2 - ei).norm().min((ei2 + ei).norm()) < tl * sz, "flip: {:?} {:?}", vh, vt);
            // both sides reach the same end-to-end displacement
            let tf = if vt.dot(&vh) < 0.0 { -vt } else { vt };
            assert!((vh + et - (tf + ei)).norm() < tl * sz, "{:?} {:?}: {:?} {:?}", vh, vt, et, ei);
            // the extras are never longer than mode 1's segments
            assert!(et.norm() <= vt.norm() * (1.0 + tl) + tl && ei.norm() <= vh.norm() * (1.0 + tl) + tl, "{:?} {:?}: {:?} {:?}", vh, vt, et, ei);
        }
    }
}
