//! The observation model of `reduce` and `cost` four observations at a time (the observations of one point): the
//! same formulas as `obs_blocks` (linearize.rs) on four lanes, written as loops over arrays of four that the compiler
//! turns into vector instructions. Two things differ from the scalar model at rounding level: the arctangent (the
//! rational approximation of `atan4`, a few 1e-16 from the library's) and sqrt(x^2 + y^2) for hypot. `SIMD=0`
//! selects the scalar model everywhere.
use crate::Real;
use crate::mat::*;

/// four lanes
#[derive(Clone, Copy)]
pub struct F4(pub [Real; 4]);
macro_rules! f4op {
    ($tr:ident, $f:ident, $op:tt) => {
        impl std::ops::$tr for F4 {
            type Output = F4;
            #[inline(always)]
            fn $f(self, o: F4) -> F4 {
                let mut r = [0.0; 4];
                for l in 0..4 {
                    r[l] = self.0[l] $op o.0[l];
                }
                F4(r)
            }
        }
        impl std::ops::$tr<Real> for F4 {
            type Output = F4;
            #[inline(always)]
            fn $f(self, o: Real) -> F4 {
                let mut r = [0.0; 4];
                for l in 0..4 {
                    r[l] = self.0[l] $op o;
                }
                F4(r)
            }
        }
    };
}
f4op!(Add, add, +);
f4op!(Sub, sub, -);
f4op!(Mul, mul, *);
f4op!(Div, div, /);
impl std::ops::Neg for F4 {
    type Output = F4;
    #[inline(always)]
    fn neg(self) -> F4 {
        let mut r = [0.0; 4];
        for l in 0..4 {
            r[l] = -self.0[l];
        }
        F4(r)
    }
}
impl F4 {
    #[inline(always)]
    pub fn splat(x: Real) -> F4 {
        F4([x; 4])
    }
    #[inline(always)]
    pub fn sqrt(self) -> F4 {
        let mut r = [0.0; 4];
        for l in 0..4 {
            r[l] = self.0[l].sqrt();
        }
        F4(r)
    }
}
pub type V4 = [F4; 3];
/// a 3x3 matrix by rows
pub type M4 = [[F4; 3]; 3];
pub const Z4: F4 = F4([0.0; 4]);
#[inline(always)]
pub fn dot4(a: &V4, b: &V4) -> F4 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[inline(always)]
pub fn cross4(a: &V4, b: &V4) -> V4 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
#[inline(always)]
pub fn mv4(m: &M4, v: &V4) -> V4 {
    [dot4(&m[0], v), dot4(&m[1], v), dot4(&m[2], v)]
}
/// row vector times matrix
#[inline(always)]
pub fn vm4(r: &V4, m: &M4) -> V4 {
    [r[0] * m[0][0] + r[1] * m[1][0] + r[2] * m[2][0], r[0] * m[0][1] + r[1] * m[1][1] + r[2] * m[2][1], r[0] * m[0][2] + r[1] * m[1][2] + r[2] * m[2][2]]
}
#[inline(always)]
pub fn m4_splat(m: &M3) -> M4 {
    let mut o = [[Z4; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            o[i][j] = F4::splat(m[(i, j)]);
        }
    }
    o
}
#[inline(always)]
pub fn set_m4(o: &mut M4, l: usize, m: &M3) {
    for i in 0..3 {
        for j in 0..3 {
            o[i][j].0[l] = m[(i, j)];
        }
    }
}
#[inline(always)]
pub fn set_v4(o: &mut V4, l: usize, v: &V3) {
    for i in 0..3 {
        o[i].0[l] = v[i];
    }
}

/// arctangent of x >= 0 on four lanes: the reduction and the rational approximation of the Cephes library (atan.c:
/// x > tan(3 pi / 8): pi/2 - atan(1/x); x > 0.66: pi/4 + atan((x - 1)/(x + 1)); then x + x z P(z)/Q(z), z = x^2),
/// without branches. Within 3e-16 of the library's value (unit test).
#[inline(always)]
pub fn atan4(x: F4) -> F4 {
    const T3P8: Real = 2.414213562373095;
    const MORE: Real = 6.123233995736765886130e-17;
    const P: [Real; 5] = [-8.750608600031904122785e-1, -1.615753718733365076637e1, -7.500855792314704667340e1, -1.228866684490136173410e2, -6.485021904942025371773e1];
    const Q: [Real; 5] = [2.485846490142306297962e1, 1.650270098316988542046e2, 4.328810604912902668951e2, 4.853903996359136964868e2, 1.945506571482613964425e2];
    let mut r = [0.0; 4];
    for l in 0..4 {
        let x = x.0[l];
        let (big, mid) = (x > T3P8, x > 0.66);
        let num = if big { -1.0 } else if mid { x - 1.0 } else { x };
        let den = if big { x } else if mid { x + 1.0 } else { 1.0 };
        let y0 = if big { crate::consts::FRAC_PI_2 } else if mid { crate::consts::FRAC_PI_4 } else { 0.0 };
        let mb = if big { MORE } else if mid { 0.5 * MORE } else { 0.0 };
        let xr = num / den;
        let z = xr * xr;
        let p = (((P[0] * z + P[1]) * z + P[2]) * z + P[3]) * z + P[4];
        let q = ((((z + Q[0]) * z + Q[1]) * z + Q[2]) * z + Q[3]) * z + Q[4];
        let t = z * p / q;
        r[l] = y0 + ((xr * t + xr) + mb);
    }
    F4(r)
}

/// what the model needs of four observations of one point (see `Win::obs4`)
pub struct In4 {
    /// Rc' R' of the frame and camera, Rc', Rc of the camera
    pub a: M4,
    pub rct: M4,
    pub rc: M4,
    /// position of the frame, Rc' tc
    pub xp: V4,
    pub tcc: V4,
    /// weight and measurement
    pub w: F4,
    pub z: [F4; 2],
    /// (PHW2) the direction weights M of the lanes by rows (m00, m01, m10, m11; the identity in a lane without one),
    /// when a lane has one: residual w M (project(q) - z), Jacobians w M J
    pub m: Option<[F4; 4]>,
}
impl In4 {
    pub fn new() -> In4 {
        In4 { a: [[Z4; 3]; 3], rct: [[Z4; 3]; 3], rc: [[Z4; 3]; 3], xp: [Z4; 3], tcc: [Z4; 3], w: Z4, z: [Z4; 2], m: None }
    }
}
/// the model of four observations: residual (times the Huber weight), its norm before the weight, the Jacobian on
/// the point and the rows of the blocks on the local columns (as `obs_blocks` makes them)
pub struct Out4 {
    /// behind the camera; on the axis (the scalar model has a special case there: that lane is done by it)
    pub behind: [bool; 4],
    pub axis: [bool; 4],
    pub r: [F4; 2],
    pub n: F4,
    pub jf: [V4; 2],
    /// pose of the observer, pose of the host (position, attitude)
    pub po: [[F4; 6]; 2],
    pub ph: [[F4; 6]; 2],
    /// rotation of the observing camera, its position, position of the host's camera
    pub kr: [V4; 2],
    pub kt: [V4; 2],
    pub kh: [V4; 2],
}
impl Out4 {
    pub fn new() -> Out4 {
        Out4 { behind: [false; 4], axis: [false; 4], r: [Z4; 2], n: Z4, jf: [[Z4; 3]; 2], po: [[Z4; 6]; 2], ph: [[Z4; 6]; 2], kr: [[Z4; 3]; 2], kt: [[Z4; 3]; 2], kh: [[Z4; 3]; 2] }
    }
}
/// The point shared by the four lanes: Ra, (u, v, rho), origin of the chart, and for a hosted point the attitude of
/// the host and rho tc of the host's camera.
pub struct Pt4<'a> {
    pub ra: &'a M3,
    pub f: &'a V3,
    pub ca: V3,
    pub host: Option<(&'a M3, V3)>,
}

/// The model (Kannala-Brandt ideal camera of `Camera::project`, noise `sigma`, Huber threshold `huber`).
/// `jac` = false: only `behind`, `axis` and `n` are computed (the same operations for them: the same numbers).
#[inline(always)]
pub fn model4(i: &In4, p: &Pt4, sigma: Real, huber: Real, jac: bool, o: &mut Out4) {
    let rho = p.f[2];
    let ra = m4_splat(p.ra);
    // A Ra by rows, e = A (ca - x) - Rc' tc, q = A Ra (u, v, 1) + rho e
    let ara = [vm4(&i.a[0], &ra), vm4(&i.a[1], &ra), vm4(&i.a[2], &ra)];
    let d = [-(i.xp[0] - p.ca[0]), -(i.xp[1] - p.ca[1]), -(i.xp[2] - p.ca[2])];
    let ad = mv4(&i.a, &d);
    let e = [ad[0] - i.tcc[0], ad[1] - i.tcc[1], ad[2] - i.tcc[2]];
    let mut q = [Z4; 3];
    for c in 0..3 {
        q[c] = (ara[c][0] * p.f[0] + ara[c][1] * p.f[1] + ara[c][2]) + e[c] * rho;
    }
    let qn = dot4(&q, &q).sqrt();
    let (x, y, z) = (q[0], q[1], q[2]);
    let r2 = x * x + y * y;
    let r = r2.sqrt();
    for l in 0..4 {
        o.behind[l] = !(z.0[l] > 1e-4 * qn.0[l]);
        o.axis[l] = r.0[l] < 1e-10;
    }
    let t = atan4(r / z);
    let t2 = t * t;
    let g = t * ((t2 * 0.01 + 1.0) - t2 * t2 * 0.002);
    let s = g / r;
    let k = 300.0 / sigma;
    let out = [s * x * k, s * y * k];
    let mut res = match &i.m {
        None => [(out[0] - i.z[0]) * i.w, (out[1] - i.z[1]) * i.w],
        Some(m) => {
            let (d0, d1) = (out[0] - i.z[0], out[1] - i.z[1]);
            [(m[0] * d0 + m[1] * d1) * i.w, (m[2] * d0 + m[3] * d1) * i.w]
        }
    };
    let n = (res[0] * res[0] + res[1] * res[1]).sqrt();
    o.n = n;
    if !jac {
        return;
    }
    let mut sw = [1.0; 4];
    for l in 0..4 {
        if huber > 0.0 && n.0[l] > huber {
            sw[l] = (huber / n.0[l]).sqrt();
        }
    }
    let sw = F4(sw);
    res = [res[0] * sw, res[1] * sw];
    o.r = res;
    // the derivative of the projection (rows), times weight and Huber weight
    let dg = (t2 * 0.03 + 1.0) - t2 * t2 * 0.01;
    let rz = r2 + z * z;
    let (dtdr, dtdz) = (z / rz, -(r / rz));
    let dsdr = dg * dtdr / r - g / r2;
    let dsdz = dg * dtdz / r;
    let c = dsdr / r;
    let f = i.w * sw * k;
    let mut pi: [V4; 2] = [[(s + c * x * x) * f, c * x * y * f, dsdz * x * f], [c * x * y * f, (s + c * y * y) * f, dsdz * y * f]];
    if let Some(m) = &i.m {
        // (PHW2) the rows of the projection's derivative through M: every block below is linear in them
        let p0 = pi[0];
        let p1 = pi[1];
        for b in 0..3 {
            pi[0][b] = m[0] * p0[b] + m[1] * p1[b];
            pi[1][b] = m[2] * p0[b] + m[3] * p1[b];
        }
    }
    // on the point: pi [A Ra_1, A Ra_2, e]
    for a in 0..2 {
        for b in 0..2 {
            o.jf[a][b] = pi[a][0] * ara[0][b] + pi[a][1] * ara[1][b] + pi[a][2] * ara[2][b];
        }
        o.jf[a][2] = dot4(&pi[a], &e);
    }
    // on the pose of the observer: position -rho pi A, attitude pi Rc' [b]x with b = Rc (q + rho Rc' tc)
    let qb = [q[0] + i.tcc[0] * rho, q[1] + i.tcc[1] * rho, q[2] + i.tcc[2] * rho];
    let b = mv4(&i.rc, &qb);
    let mut pa = [[Z4; 3]; 2];
    let mut pr = [[Z4; 3]; 2];
    for a in 0..2 {
        pa[a] = vm4(&pi[a], &i.a);
        pr[a] = vm4(&pi[a], &i.rct);
        let cr = cross4(&pr[a], &b);
        o.po[a] = [-(pa[a][0] * rho), -(pa[a][1] * rho), -(pa[a][2] * rho), cr[0], cr[1], cr[2]];
        // on the rotation of the observing camera: pi [q]x; on its position: -rho pi Rc'
        o.kr[a] = cross4(&pi[a], &q);
        o.kt[a] = [-(pr[a][0] * rho), -(pr[a][1] * rho), -(pr[a][2] * rho)];
    }
    // on the pose of the host: position rho pi A, attitude -pi A Rh [rho tc]x; on the position of its camera:
    // rho pi A Rh
    if let Some((hr, lever)) = &p.host {
        let hr4 = m4_splat(hr);
        let lv = [F4::splat(lever[0]), F4::splat(lever[1]), F4::splat(lever[2])];
        for a in 0..2 {
            let pah = vm4(&pa[a], &hr4);
            let h = cross4(&lv, &pah);
            o.ph[a] = [pa[a][0] * rho, pa[a][1] * rho, pa[a][2] * rho, h[0], h[1], h[2]];
            o.kh[a] = [pah[0] * rho, pah[1] * rho, pah[2] * rho];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn arctangent_of_four() {
        let mut worst = 0.0 as Real;
        let mut x = 1e-9;
        while x < 1e6 {
            let v = atan4(F4([x, 1.37 * x, 0.66, 2.414213562373095]));
            for (a, b) in v.0.iter().zip([x, 1.37 * x, 0.66, 2.414213562373095]) {
                worst = worst.max((a - b.atan()).abs() / b.atan());
            }
            x *= 1.003;
        }
        assert!(atan4(F4([0.0; 4])).0[0] == 0.0);
        assert!(worst < crate::tol(4e-16), "relative error {}", worst);
    }
    /// time of one call (four observations): `cargo test --release -- --ignored --nocapture model4_time`
    #[test]
    #[ignore]
    fn model4_time() {
        let mut i = In4::new();
        for l in 0..4 {
            set_m4(&mut i.a, l, &M3::identity());
            set_m4(&mut i.rct, l, &M3::identity());
            set_m4(&mut i.rc, l, &M3::identity());
            set_v4(&mut i.xp, l, &V3::new(0.1 * l as Real, 0.2, -0.1));
            set_v4(&mut i.tcc, l, &V3::new(0.05, 0.0, 0.01));
            i.w.0[l] = 1.2;
        }
        let (ra, f, hr) = (M3::identity(), V3::new(0.1, -0.2, 0.3), M3::identity());
        let p = Pt4 { ra: &ra, f: &f, ca: V3::new(0.3, 0.1, 0.0), host: Some((&hr, V3::new(0.01, 0.02, 0.0))) };
        let mut o = Out4::new();
        for jac in [true, false] {
            let t = std::time::Instant::now();
            let mut s = 0.0;
            for k in 0..2_000_000 {
                i.z[0].0[k & 3] = 1e-9 * k as Real;
                model4(std::hint::black_box(&i), &p, 0.3, 1.5, jac, &mut o);
                s += o.n.0[0];
            }
            println!("model4 (jacobians {}): {:.1} ns per call of four, sum {}", jac, t.elapsed().as_secs_f64() * 1e9 / 2e6, s);
        }
    }
}
