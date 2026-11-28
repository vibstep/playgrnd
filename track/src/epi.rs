//! Fundamental matrix by RANSAC over 7-point samples, as cv::findFundamentalMat(.., FM_RANSAC, thr, conf) runs it:
//! OpenCV's random generator with its fixed seed, the same sampling, the null space of the 7-point system as OpenCV's
//! SVD completes it (it orders the solutions of a sample), the cubic of the 7-point pencil, the larger of
//! the two squared epipolar distances as the error, the adaptive iteration count, the best sample's matrix returned
//! without refitting.
use crate::cam::M3;

pub struct CvRng(pub u64);

impl CvRng {
    pub fn new() -> CvRng {
        CvRng(u64::MAX)
    }
    #[inline]
    pub fn next(&mut self) -> u32 {
        self.0 = (self.0 as u32 as u64).wrapping_mul(4164903690) + (self.0 >> 32);
        self.0 as u32
    }
    #[inline]
    pub fn uniform(&mut self, a: i32, b: i32) -> i32 {
        if a == b {
            a
        } else {
            (self.next() % (b - a) as u32) as i32 + a
        }
    }
}

/// cv::solveCubic for c[0] x^3 + c[1] x^2 + c[2] x + c[3] = 0; returns the number of real roots found.
pub fn solve_cubic(c: &[f64; 4], r: &mut [f64; 3]) -> i32 {
    let (a0, mut a1, mut a2, mut a3) = (c[0], c[1], c[2], c[3]);
    let (mut x0, mut x1, mut x2) = (0.0, 0.0, 0.0);
    let n;
    if a0 == 0.0 {
        if a1 == 0.0 {
            if a2 == 0.0 {
                n = if a3 == 0.0 { -1 } else { 0 };
            } else {
                x0 = -a3 / a2;
                n = 1;
            }
        } else {
            let mut d = a2 * a2 - 4.0 * a1 * a3;
            if d >= 0.0 {
                d = d.sqrt();
                let q1 = (-a2 + d) * 0.5;
                let q2 = (a2 + d) * -0.5;
                if q1.abs() > q2.abs() {
                    x0 = q1 / a1;
                    x1 = a3 / q1;
                } else {
                    x0 = q2 / a1;
                    x1 = a3 / q2;
                }
                n = if d > 0.0 { 2 } else { 1 };
            } else {
                n = 0;
            }
        }
    } else {
        let i0 = 1.0 / a0;
        a1 *= i0;
        a2 *= i0;
        a3 *= i0;
        let q = (a1 * a1 - 3.0 * a2) * (1.0 / 9.0);
        let rr = (2.0 * a1 * a1 * a1 - 9.0 * a1 * a2 + 27.0 * a3) * (1.0 / 54.0);
        let qc = q * q * q;
        let d = qc - rr * rr;
        if d > 0.0 {
            let theta = (rr / qc.sqrt()).acos();
            let t0 = -2.0 * q.sqrt();
            let t1 = theta * (1.0 / 3.0);
            let t2 = a1 * (1.0 / 3.0);
            x0 = t0 * t1.cos() - t2;
            x1 = t0 * (t1 + 2.0 * std::f64::consts::PI / 3.0).cos() - t2;
            x2 = t0 * (t1 + 4.0 * std::f64::consts::PI / 3.0).cos() - t2;
            n = 3;
        } else if d == 0.0 {
            if rr >= 0.0 {
                x0 = -2.0 * rr.powf(1.0 / 3.0) - a1 / 3.0;
                x1 = rr.powf(1.0 / 3.0) - a1 / 3.0;
            } else {
                x0 = 2.0 * (-rr).powf(1.0 / 3.0) - a1 / 3.0;
                x1 = -(-rr).powf(1.0 / 3.0) - a1 / 3.0;
            }
            n = if x0 == x1 { 1 } else { 2 };
            if x0 == x1 {
                x1 = 0.0;
            }
        } else {
            let e0 = ((-d).sqrt() + rr.abs()).powf(1.0 / 3.0);
            let e = if rr > 0.0 { -e0 } else { e0 };
            x0 = (e + q / e) - a1 * (1.0 / 3.0);
            n = 1;
        }
    }
    *r = [x0, x1, x2];
    n
}

#[inline]
fn dot9(a: &[f64; 9], b: &[f64; 9]) -> f64 {
    (0..9).map(|k| a[k] * b[k]).sum()
}

/// The two vectors spanning the null space of the 7 x 9 system that OpenCV's run7Point uses: the last two rows of Vt
/// of SVDecomp(FULL_UV). OpenCV's Jacobi SVD completes the basis of the row space with two fixed vectors (its RNG
/// seeded 0x12345678, entries +-1/9), each orthogonalized twice against the rows before it (with an L1 rescaling
/// after each projection) and normalized. The result depends on the row space only, not on the basis of it used
/// here (modified Gram-Schmidt, twice). The basis matters beyond rounding: it orders the up to three solutions of a
/// sample, and between two solutions with the same inlier count the first one is kept (2026-11-23: a Gauss-Jordan
/// basis made another choice than OpenCV in about one image in 500 on TUM-VI outdoors).
fn null2(a: &[[f64; 9]; 7]) -> Option<([f64; 9], [f64; 9])> {
    let mut q: Vec<[f64; 9]> = Vec::with_capacity(9);
    for row in a {
        let mut v = *row;
        for _ in 0..2 {
            for b in &q {
                let d = dot9(&v, b);
                for k in 0..9 {
                    v[k] -= d * b[k];
                }
            }
        }
        let n = dot9(&v, &v).sqrt();
        if !(n > 0.0 && n.is_finite()) {
            return None; // rows exactly dependent (OpenCV would draw further vectors; not reached by valid samples)
        }
        q.push(v.map(|x| x / n));
    }
    let mut rng = CvRng(0x12345678);
    let eps = f64::EPSILON * 10.0;
    for _ in 0..2 {
        let mut v = [0f64; 9];
        for x in v.iter_mut() {
            *x = if rng.next() & 256 != 0 { 1.0 / 9.0 } else { -1.0 / 9.0 };
        }
        for _ in 0..2 {
            for b in &q {
                let sd = dot9(&v, b);
                let mut asum = 0.0;
                for k in 0..9 {
                    v[k] -= sd * b[k];
                    asum += v[k].abs();
                }
                let s = if asum > eps * 100.0 { 1.0 / asum } else { 0.0 };
                for x in v.iter_mut() {
                    *x *= s;
                }
            }
        }
        let n = dot9(&v, &v).sqrt();
        if !(n > f64::MIN_POSITIVE) {
            return None;
        }
        q.push(v.map(|x| x / n));
    }
    Some((q[7], q[8]))
}

/// cv's run7Point: up to three matrices F with m2' F m1 = 0 for the 7 pairs.
pub fn seven_point(m1: &[[f32; 2]; 7], m2: &[[f32; 2]; 7], out: &mut [M3; 3]) -> usize {
    let (mut c1, mut c2) = ([0f64; 2], [0f64; 2]);
    for i in 0..7 {
        c1[0] += m1[i][0] as f64;
        c1[1] += m1[i][1] as f64;
        c2[0] += m2[i][0] as f64;
        c2[1] += m2[i][1] as f64;
    }
    let t = 1.0 / 7.0;
    c1 = [c1[0] * t, c1[1] * t];
    c2 = [c2[0] * t, c2[1] * t];
    let (mut sc1, mut sc2) = (0f64, 0f64);
    for i in 0..7 {
        sc1 += (m1[i][0] as f64 - c1[0]).hypot(m1[i][1] as f64 - c1[1]);
        sc2 += (m2[i][0] as f64 - c2[0]).hypot(m2[i][1] as f64 - c2[1]);
    }
    sc1 *= t;
    sc2 *= t;
    if sc1 < f32::EPSILON as f64 || sc2 < f32::EPSILON as f64 {
        return 0;
    }
    let sc1 = 2f64.sqrt() / sc1;
    let sc2 = 2f64.sqrt() / sc2;
    let mut a = [[0f64; 9]; 7];
    for i in 0..7 {
        let x0 = (m1[i][0] as f64 - c1[0]) * sc1;
        let y0 = (m1[i][1] as f64 - c1[1]) * sc1;
        let x1 = (m2[i][0] as f64 - c2[0]) * sc2;
        let y1 = (m2[i][1] as f64 - c2[1]) * sc2;
        a[i] = [x1 * x0, x1 * y0, x1, y1 * x0, y1 * y0, y1, x0, y0, 1.0];
    }
    let (mut f1, f2) = match null2(&a) {
        Some(v) => v,
        None => return 0,
    };
    for i in 0..9 {
        f1[i] -= f2[i];
    }
    let mut c = [0f64; 4];
    let mut t0 = f2[4] * f2[8] - f2[5] * f2[7];
    let mut t1 = f2[3] * f2[8] - f2[5] * f2[6];
    let mut t2 = f2[3] * f2[7] - f2[4] * f2[6];
    c[3] = f2[0] * t0 - f2[1] * t1 + f2[2] * t2;
    c[2] = f1[0] * t0 - f1[1] * t1 + f1[2] * t2 - f1[3] * (f2[1] * f2[8] - f2[2] * f2[7]) + f1[4] * (f2[0] * f2[8] - f2[2] * f2[6])
        - f1[5] * (f2[0] * f2[7] - f2[1] * f2[6])
        + f1[6] * (f2[1] * f2[5] - f2[2] * f2[4])
        - f1[7] * (f2[0] * f2[5] - f2[2] * f2[3])
        + f1[8] * (f2[0] * f2[4] - f2[1] * f2[3]);
    t0 = f1[4] * f1[8] - f1[5] * f1[7];
    t1 = f1[3] * f1[8] - f1[5] * f1[6];
    t2 = f1[3] * f1[7] - f1[4] * f1[6];
    c[0] = f1[0] * t0 - f1[1] * t1 + f1[2] * t2;
    c[1] = f2[0] * t0 - f2[1] * t1 + f2[2] * t2 - f2[3] * (f1[1] * f1[8] - f1[2] * f1[7]) + f2[4] * (f1[0] * f1[8] - f1[2] * f1[6])
        - f2[5] * (f1[0] * f1[7] - f1[1] * f1[6])
        + f2[6] * (f1[1] * f1[5] - f1[2] * f1[4])
        - f2[7] * (f1[0] * f1[5] - f1[2] * f1[3])
        + f2[8] * (f1[0] * f1[4] - f1[1] * f1[3]);
    let mut r = [0f64; 3];
    let n = solve_cubic(&c, &mut r);
    if n < 1 || n > 3 {
        return 0;
    }
    for k in 0..n as usize {
        let mut lambda = r[k];
        let mut mu = 1.0;
        let s = f1[8] * r[k] + f2[8];
        let mut f = [0f64; 9];
        if s.abs() > f64::EPSILON {
            mu = 1.0 / s;
            lambda *= mu;
            f[8] = 1.0;
        } else {
            f[8] = 0.0;
        }
        for i in 0..8 {
            f[i] = f1[i] * lambda + f2[i] * mu;
        }
        // back to the original coordinates: F = T2' F T1, T = [s 0 -s c0; 0 s -s c1; 0 0 1]
        let fm = [[f[0], f[1], f[2]], [f[3], f[4], f[5]], [f[6], f[7], f[8]]];
        let t1m = [[sc1, 0.0, -sc1 * c1[0]], [0.0, sc1, -sc1 * c1[1]], [0.0, 0.0, 1.0]];
        let t2t = [[sc2, 0.0, 0.0], [0.0, sc2, 0.0], [-sc2 * c2[0], -sc2 * c2[1], 1.0]];
        let mut g = crate::cam::mat3_mul(&t2t, &crate::cam::mat3_mul(&fm, &t1m));
        if g[2][2].abs() > f64::EPSILON {
            let s = 1.0 / g[2][2];
            for row in g.iter_mut() {
                for v in row.iter_mut() {
                    *v *= s;
                }
            }
        }
        out[k] = g;
    }
    n as usize
}

fn collinear(m: &[[f32; 2]], count: usize) -> bool {
    let i = count - 1;
    for j in 0..i {
        let dx1 = (m[j][0] - m[i][0]) as f64;
        let dy1 = (m[j][1] - m[i][1]) as f64;
        for k in 0..j {
            let dx2 = (m[k][0] - m[i][0]) as f64;
            let dy2 = (m[k][1] - m[i][1]) as f64;
            if (dx2 * dy1 - dy2 * dx1).abs() <= f32::EPSILON as f64 * (dx1.abs() + dy1.abs() + dx2.abs() + dy2.abs()) {
                return true;
            }
        }
    }
    false
}

/// the larger of the squared distances of each point from the epipolar line of its partner
#[inline]
pub fn f_error(f: &M3, a: [f32; 2], b: [f32; 2]) -> f32 {
    let (x1, y1, x2, y2) = (a[0] as f64, a[1] as f64, b[0] as f64, b[1] as f64);
    let la = f[0][0] * x1 + f[0][1] * y1 + f[0][2];
    let lb = f[1][0] * x1 + f[1][1] * y1 + f[1][2];
    let lc = f[2][0] * x1 + f[2][1] * y1 + f[2][2];
    let s2 = 1.0 / (la * la + lb * lb);
    let d2 = x2 * la + y2 * lb + lc;
    let ma = f[0][0] * x2 + f[1][0] * y2 + f[2][0];
    let mb = f[0][1] * x2 + f[1][1] * y2 + f[2][1];
    let mc = f[0][2] * x2 + f[1][2] * y2 + f[2][2];
    let s1 = 1.0 / (ma * ma + mb * mb);
    let d1 = x1 * ma + y1 * mb + mc;
    (d1 * d1 * s1).max(d2 * d2 * s2) as f32
}

fn update_iters(p: f64, ep: f64, model_points: i32, max_iters: i32) -> i32 {
    let p = p.clamp(0.0, 1.0);
    let ep = ep.clamp(0.0, 1.0);
    let num = (1.0 - p).max(f64::MIN_POSITIVE);
    let denom = 1.0 - (1.0 - ep).powi(model_points);
    if denom < f64::MIN_POSITIVE {
        return 0;
    }
    let num = num.ln();
    let denom = denom.ln();
    if denom >= 0.0 || -num >= max_iters as f64 * (-denom) {
        max_iters
    } else {
        (num / denom).round_ties_even() as i32
    }
}

/// F with m2' F m1 = 0 and the inlier mask of the best sample; None as OpenCV returns nothing (fewer than 15 points
/// are not taken by its RANSAC branch; the Python tracker calls it with at least 20).
pub fn find_fundamental_ransac(m1: &[[f32; 2]], m2: &[[f32; 2]], thresh: f64, conf: f64) -> Option<(M3, Vec<bool>)> {
    find_fundamental_ransac_seed(m1, m2, thresh, conf, u64::MAX)
}

/// The same with another start of the random generator (u64::MAX is OpenCV's): other samples, an equally valid result.
pub fn find_fundamental_ransac_seed(m1: &[[f32; 2]], m2: &[[f32; 2]], thresh: f64, conf: f64, seed: u64) -> Option<(M3, Vec<bool>)> {
    let count = m1.len();
    if count < 15 {
        return None;
    }
    let thr = if thresh <= 0.0 { 3.0 } else { thresh };
    let conf = if conf < f64::EPSILON || conf > 1.0 - f64::EPSILON { 0.99 } else { conf };
    let t2 = (thr * thr) as f32;
    let mut rng = CvRng(if seed == 0 { u64::MAX } else { seed });
    let mut niters = 1000i32;
    let mut best: Option<M3> = None;
    let mut best_mask = vec![false; count];
    let mut mask = vec![false; count];
    let mut max_good = 0usize;
    let mut models = [[[0f64; 3]; 3]; 3];
    let mut iter = 0;
    while iter < niters {
        // a sample of 7 different points, no three of them on a line
        let mut idx = [0usize; 7];
        let (mut s1, mut s2) = ([[0f32; 2]; 7], [[0f32; 2]; 7]);
        let mut found = false;
        for _ in 0..10000 {
            for i in 0..7 {
                let mut k = rng.uniform(0, count as i32) as usize;
                while idx[..i].contains(&k) {
                    k = rng.uniform(0, count as i32) as usize;
                }
                idx[i] = k;
                s1[i] = m1[k];
                s2[i] = m2[k];
            }
            if !collinear(&s1, 7) && !collinear(&s2, 7) {
                found = true;
                break;
            }
        }
        if !found {
            if iter == 0 {
                return None;
            }
            break;
        }
        let n = seven_point(&s1, &s2, &mut models);
        for f in &models[..n] {
            let mut good = 0;
            for i in 0..count {
                let g = f_error(f, m1[i], m2[i]) <= t2;
                mask[i] = g;
                good += g as usize;
            }
            if good > max_good.max(6) {
                std::mem::swap(&mut mask, &mut best_mask);
                best = Some(*f);
                max_good = good;
                niters = update_iters(conf, (count - good) as f64 / count as f64, 7, niters);
            }
        }
        iter += 1;
    }
    best.map(|f| (f, best_mask))
}
