//! Rotations, the navigation state, the inertial integration and the inertial links between frames
//! (sliding.cpp: `Nav`, `Imu`, `predict`, `boxplus`, `boxminus`, `makePre`; farlift.cpp: `Link`, `makeLink`,
//! `backLink`; brk.cpp: `transition`; core.hpp: `skew`, `expR`, `jr`). The conversions between rotation matrices,
//! quaternions and angle-axis follow Eigen's, branch by branch.
use crate::Real;
use crate::mat::*;
use nalgebra::SMatrix;

pub fn skew(v: &V3) -> M3 {
    M3::new(0.0, -v.z, v.y, v.z, 0.0, -v.x, -v.y, v.x, 0.0)
}
/// `AngleAxisd(angle, axis).toRotationMatrix()`
pub fn angle_axis_matrix(angle: Real, axis: &V3) -> M3 {
    let (s, c) = (angle.sin(), angle.cos());
    let sin_axis = s * axis;
    let cos1_axis = (1.0 - c) * axis;
    let mut res = M3::zeros();
    let mut tmp = cos1_axis.x * axis.y;
    res[(0, 1)] = tmp - sin_axis.z;
    res[(1, 0)] = tmp + sin_axis.z;
    tmp = cos1_axis.x * axis.z;
    res[(0, 2)] = tmp + sin_axis.y;
    res[(2, 0)] = tmp - sin_axis.y;
    tmp = cos1_axis.y * axis.z;
    res[(1, 2)] = tmp - sin_axis.x;
    res[(2, 1)] = tmp + sin_axis.x;
    res[(0, 0)] = cos1_axis.x * axis.x + c;
    res[(1, 1)] = cos1_axis.y * axis.y + c;
    res[(2, 2)] = cos1_axis.z * axis.z + c;
    res
}
pub fn exp_r(w: &V3) -> M3 {
    let a = w.norm();
    if a < 1e-14 {
        M3::identity()
    } else {
        angle_axis_matrix(a, &(w / a))
    }
}
/// right Jacobian of the exponential
pub fn jr(w: &V3) -> M3 {
    let a = w.norm();
    let s = skew(w);
    if a < crate::prec!(1e-5, 4e-2) {
        return M3::identity() - 0.5 * s + s * s / 6.0;
    }
    M3::identity() - (1.0 - a.cos()) / (a * a) * s + (a - a.sin()) / (a * a * a) * s * s
}
/// quaternion (w, x, y, z) of a rotation matrix (`Quaterniond(R)`, Shoemake's method as in Eigen)
pub fn quat_of(m: &M3) -> [Real; 4] {
    let mut q = [0.0; 4]; // x y z w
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
    [q[3], q[0], q[1], q[2]]
}
/// rotation matrix of a quaternion (w, x, y, z) (`toRotationMatrix`; the quaternion is taken as it is)
pub fn quat_matrix(q: &[Real; 4]) -> M3 {
    let (w, x, y, z) = (q[0], q[1], q[2], q[3]);
    let (tx, ty, tz) = (2.0 * x, 2.0 * y, 2.0 * z);
    let (twx, twy, twz) = (tx * w, ty * w, tz * w);
    let (txx, txy, txz) = (tx * x, ty * x, tz * x);
    let (tyy, tyz, tzz) = (ty * y, tz * y, tz * z);
    M3::new(1.0 - (tyy + tzz), txy - twz, txz + twy, txy + twz, 1.0 - (txx + tzz), tyz - twx, txz - twy, tyz + twx, 1.0 - (txx + tyy))
}
/// `q.normalized().toRotationMatrix()`
pub fn quat_normalized_matrix(q: &[Real; 4]) -> M3 {
    let n = (q[1] * q[1] + q[2] * q[2] + q[3] * q[3] + q[0] * q[0]).sqrt();
    quat_matrix(&[q[0] / n, q[1] / n, q[2] / n, q[3] / n])
}
/// rotation vector of a rotation matrix (`AngleAxisd a(R); a.axis() * a.angle()`)
pub fn log_r(r: &M3) -> V3 {
    let q = quat_of(r);
    let vec = V3::new(q[1], q[2], q[3]);
    let mut n = vec.norm();
    if n < Real::EPSILON {
        // (Eigen: stableNorm)
        let s = vec.amax();
        n = if s > 0.0 { s * (vec / s).norm() } else { 0.0 };
    }
    if n != 0.0 {
        let angle = 2.0 * n.atan2(q[0].abs());
        if q[0] < 0.0 {
            n = -n;
        }
        (vec / n) * angle
    } else {
        V3::new(1.0, 0.0, 0.0) * 0.0
    }
}
/// `Quaterniond::FromTwoVectors(a, b).toRotationMatrix()`
pub fn rot_two_vectors(a: &V3, b: &V3) -> M3 {
    let v0 = a.normalize();
    let v1 = b.normalize();
    let mut c = v1.dot(&v0);
    if c < -1.0 + crate::prec!(1e-12, 1e-6) {
        // nearly opposite: the axis is the direction orthogonal to both (Eigen: the last right singular vector of [v0'; v1'])
        c = c.max(-1.0);
        let m = SMatrix::<Real, 2, 3>::from_rows(&[v0.transpose(), v1.transpose()]);
        let svd = nalgebra::SVD::new(m.transpose() * m, true, true);
        let vt = svd.v_t.unwrap();
        let mut k = 0;
        for i in 1..3 {
            if svd.singular_values[i] < svd.singular_values[k] {
                k = i;
            }
        }
        let axis = V3::new(vt[(k, 0)], vt[(k, 1)], vt[(k, 2)]);
        let w2 = (1.0 + c) * 0.5;
        let v = axis * (1.0 - w2).sqrt();
        return quat_matrix(&[w2.sqrt(), v.x, v.y, v.z]);
    }
    let axis = v0.cross(&v1);
    let s = ((1.0 + c) * 2.0).sqrt();
    let invs = 1.0 / s;
    let v = axis * invs;
    quat_matrix(&[s * 0.5, v.x, v.y, v.z])
}

/// Navigation state: position, velocity (world), accelerometer and gyroscope biases, attitude (body to world).
/// Error coordinates (15): position, attitude (right perturbation), velocity, accelerometer bias, gyroscope bias.
#[derive(Clone, Copy, Debug)]
pub struct Nav {
    pub p: V3,
    pub v: V3,
    pub ba: V3,
    pub bg: V3,
    pub r: M3,
}
impl Default for Nav {
    fn default() -> Self {
        Nav { p: V3::zeros(), v: V3::zeros(), ba: V3::zeros(), bg: V3::zeros(), r: M3::identity() }
    }
}
/// one inertial sample: specific force, angular rate, duration
#[derive(Clone, Copy, Debug)]
pub struct Imu {
    pub a: V3,
    pub w: V3,
    pub dt: f64,
}
impl Default for Imu {
    fn default() -> Self {
        Imu { a: V3::zeros(), w: V3::zeros(), dt: 0.0 }
    }
}
/// What the inertial integration needs besides the samples (globals of sliding.cpp): gravity (GRAVITY overrides its
/// magnitude), the random walks of the biases (m/s^2/sqrt(s), rad/s/sqrt(s)) and a deterministic bias drift per
/// second (zero in brk.cpp, kept because `predict` and `transition` have it).
#[derive(Clone, Copy, Debug)]
pub struct Inertial {
    pub grav: V3,
    pub ba_walk: Real,
    /// (BAWZ) the walk of the accelerometer bias along the sensor's z axis where it is not `ba_walk` (negative: it
    /// is). On a board that stands level this is the axis along gravity, whose bias is the one that moves with the
    /// board's temperature (docs/reports/uzhfpv.md: 0.1 to 0.4 m/s2 in the seconds after a take-off).
    pub ba_walk_z: Real,
    pub bg_walk: Real,
    pub ba_rate: V3,
    pub bg_rate: V3,
    /// (EARTHLAT, EARTHNORTH, EARTHW ... : `io::earth_setup`) the Earth's rotation to first order. The
    /// world frame is fixed to the Earth (z up along the plumb line), so the gyroscope, which measures the rate
    /// against inertial space, reads w_meas = w + R' earth_w + bg (w: rate of the body against the world, R: body to
    /// world), and the velocity in the world obeys v' = R a + grav - 2 earth_c x v (Coriolis; the centrifugal
    /// acceleration is part of `grav`, which is the gravity a plumb line shows, and its change over a kilometre is
    /// 5e-6 m/s2). `earth_w`: the rate vector used in the gyroscope model, `earth_c`: the one used in the Coriolis
    /// term (world frame, rad/s; they differ only when components are switched separately). `earth_on` false:
    /// neither is used and the code computes exactly what it computed without them. `earth_jac`: the derivatives of
    /// the two terms by the attitude and the velocity are added to the transition (7e-5 x dt relative).
    pub earth_on: bool,
    pub earth_w: V3,
    pub earth_c: V3,
    pub earth_jac: bool,
}
impl Inertial {
    pub fn new(gravity: Real) -> Self {
        Inertial { grav: V3::new(0.0, 0.0, -gravity), ba_walk: 0.002, ba_walk_z: -1.0, bg_walk: 0.0002, ba_rate: V3::zeros(), bg_rate: V3::zeros(), earth_on: false, earth_w: V3::zeros(), earth_c: V3::zeros(), earth_jac: false }
    }
    /// the walk of the accelerometer bias along axis `i` of the sensor
    pub fn ba_walk_of(&self, i: usize) -> Real {
        if i == 2 && self.ba_walk_z >= 0.0 { self.ba_walk_z } else { self.ba_walk }
    }
}
/// The Earth's rate (rad/s; one turn per sidereal day)
pub const EARTH_RATE: f64 = 7.292115e-5;
/// The Earth's rate vector in a world frame with z up: latitude `lat_deg` (north positive), true north at `north_deg`
/// from the world x axis towards the world y axis (counter-clockwise seen from above). The vector points to the
/// celestial pole: `rate cos(lat)` along north, `rate sin(lat)` up (northern hemisphere: the Earth turns
/// counter-clockwise seen from above). Returns (horizontal part, vertical part).
pub fn earth_vec(lat_deg: f64, north_deg: f64) -> (V3, V3) {
    let (lat, az) = (lat_deg.to_radians(), north_deg.to_radians());
    let h = EARTH_RATE * lat.cos();
    (V3::new((h * az.cos()) as Real, (h * az.sin()) as Real, 0.0), V3::new(0.0, 0.0, (EARTH_RATE * lat.sin()) as Real))
}
/// (EARTH, `earth_jac`) the derivatives of the Earth terms added to the one-sample transition F of `predict`:
/// `eu` = R' earth_w at the start of the step. A right perturbation d of the attitude changes the rate used by
/// -[eu]x d, and the blocks of F on the gyroscope bias are minus the derivatives by the rate; the Coriolis term
/// gives d v' / d v = -2 dt [c]x and d p' / d v = -dt^2 [c]x.
pub fn earth_f(f: &mut M15, eu: &V3, c: &V3, dt: Real) {
    let su = skew(eu);
    for r in [0usize, 3, 6] {
        let b: M3 = f.fixed_view::<3, 3>(r, 12).into_owned();
        let a: M3 = f.fixed_view::<3, 3>(r, 3).into_owned();
        f.fixed_view_mut::<3, 3>(r, 3).copy_from(&(a + b * su));
    }
    let sc = skew(c);
    let a: M3 = f.fixed_view::<3, 3>(6, 6).into_owned();
    f.fixed_view_mut::<3, 3>(6, 6).copy_from(&(a - 2.0 * dt * sc));
    let a: M3 = f.fixed_view::<3, 3>(0, 6).into_owned();
    f.fixed_view_mut::<3, 3>(0, 6).copy_from(&(a - dt * dt * sc));
}

pub fn boxplus(x: &Nav, d: &[Real]) -> Nav {
    let mut y = *x;
    y.p += V3::new(d[0], d[1], d[2]);
    y.r = x.r * exp_r(&V3::new(d[3], d[4], d[5]));
    y.v += V3::new(d[6], d[7], d[8]);
    y.ba += V3::new(d[9], d[10], d[11]);
    y.bg += V3::new(d[12], d[13], d[14]);
    y
}
pub fn boxminus(a: &Nav, b: &Nav) -> V15 {
    let mut d = V15::zeros();
    d.fixed_rows_mut::<3>(0).copy_from(&(a.p - b.p));
    d.fixed_rows_mut::<3>(3).copy_from(&log_r(&(b.r.transpose() * a.r)));
    d.fixed_rows_mut::<3>(6).copy_from(&(a.v - b.v));
    d.fixed_rows_mut::<3>(9).copy_from(&(a.ba - b.ba));
    d.fixed_rows_mut::<3>(12).copy_from(&(a.bg - b.bg));
    d
}

/// Mean propagation; with `cov` the error covariance is accumulated from zero (accelerometer and gyroscope noise
/// densities sa, sg, bias walks of `g`).
pub fn predict(g: &Inertial, x: &Nav, imu: &[Imu], sa: Real, sg: Real, mut cov: Option<&mut M15>) -> Nav {
    // (PREINT=1) the RC pre-integrator instead (src/pre/factor.rs)
    if crate::pre::on() {
        return crate::pre::factor::predict(g, x, imu, sa, sg, cov);
    }
    let mut x = *x;
    if let Some(c) = cov.as_deref_mut() {
        *c = M15::zeros();
    }
    for im in imu {
        let dt = im.dt as Real;
        let (w, a) = (im.w - x.bg, im.a - x.ba);
        // (EARTH) the rate against the Earth: the Earth's rate in the body at the attitude of the start of the step
        let eu = if g.earth_on { x.r.transpose() * g.earth_w } else { V3::zeros() };
        let w = if g.earth_on { w - eu } else { w };
        let mid = x.r * exp_r(&(0.5 * w * dt));
        let aw = mid * a + g.grav;
        // (EARTH) Coriolis acceleration with the velocity of the start of the step
        let aw = if g.earth_on { aw - 2.0 * g.earth_c.cross(&x.v) } else { aw };
        if let Some(c) = cov.as_deref_mut() {
            let mut f = M15::identity();
            let ms = mid * skew(&a);
            let eh = exp_r(&(-0.5 * w * dt));
            let jh = jr(&(0.5 * w * dt));
            let i3 = M3::identity();
            f.fixed_view_mut::<3, 3>(0, 6).copy_from(&(dt * i3));
            f.fixed_view_mut::<3, 3>(0, 3).copy_from(&(-0.5 * dt * dt * ms * eh));
            f.fixed_view_mut::<3, 3>(0, 9).copy_from(&(-0.5 * dt * dt * mid));
            f.fixed_view_mut::<3, 3>(6, 3).copy_from(&(-dt * ms * eh));
            f.fixed_view_mut::<3, 3>(6, 9).copy_from(&(-dt * mid));
            f.fixed_view_mut::<3, 3>(3, 3).copy_from(&exp_r(&(-w * dt)));
            f.fixed_view_mut::<3, 3>(3, 12).copy_from(&(-dt * jr(&(w * dt))));
            f.fixed_view_mut::<3, 3>(6, 12).copy_from(&(0.5 * dt * dt * ms * jh));
            f.fixed_view_mut::<3, 3>(0, 12).copy_from(&(0.25 * dt * dt * dt * ms * jh));
            if g.earth_on && g.earth_jac {
                earth_f(&mut f, &eu, &g.earth_c, dt);
            }
            let mut ga = SMatrix::<Real, 15, 3>::zeros();
            let mut gg = SMatrix::<Real, 15, 3>::zeros();
            ga.fixed_view_mut::<3, 3>(0, 0).copy_from(&(0.5 * dt * dt * mid));
            ga.fixed_view_mut::<3, 3>(6, 0).copy_from(&(dt * mid));
            gg.fixed_view_mut::<3, 3>(3, 0).copy_from(&(dt * jr(&(w * dt))));
            gg.fixed_view_mut::<3, 3>(6, 0).copy_from(&(-0.5 * dt * dt * ms * jh));
            gg.fixed_view_mut::<3, 3>(0, 0).copy_from(&(-0.25 * dt * dt * dt * ms * jh));
            let mut q = (sa * sa / dt) * ga * ga.transpose() + (sg * sg / dt) * gg * gg.transpose();
            for i in 0..3 {
                q[(9 + i, 9 + i)] += g.ba_walk_of(i) * g.ba_walk_of(i) * dt;
                q[(12 + i, 12 + i)] += g.bg_walk * g.bg_walk * dt;
            }
            *c = f * *c * f.transpose() + q;
        }
        x.p += x.v * dt + 0.5 * aw * dt * dt;
        x.v += aw * dt;
        x.r *= exp_r(&(w * dt));
        x.ba += g.ba_rate * dt;
        x.bg += g.bg_rate * dt;
    }
    x
}

/// State transition of `predict` in the boxplus error coordinates (as in fast.cpp); the predicted state in `xp`.
pub fn transition(g: &Inertial, x: &Nav, imu: &[Imu], xp: Option<&mut Nav>) -> M15 {
    // (PREINT=1) the RC pre-integrator instead (src/pre/factor.rs)
    if crate::pre::on() {
        return crate::pre::factor::transition(g, x, imu, xp);
    }
    let mut x = *x;
    // (the transition by rows: `mul_f_rows`)
    let mut rows = [[0.0 as Real; 16]; 15];
    for (i, r) in rows.iter_mut().enumerate() {
        r[i] = 1.0;
    }
    let i3 = M3::identity();
    for im in imu {
        let dt = im.dt as Real;
        let (w, a) = (im.w - x.bg, im.a - x.ba);
        // (EARTH) as in `predict`
        let eu = if g.earth_on { x.r.transpose() * g.earth_w } else { V3::zeros() };
        let w = if g.earth_on { w - eu } else { w };
        let mid = x.r * exp_r(&(0.5 * w * dt));
        let aw = mid * a + g.grav;
        let aw = if g.earth_on { aw - 2.0 * g.earth_c.cross(&x.v) } else { aw };
        let ms = mid * skew(&a);
        let eh = exp_r(&(-0.5 * w * dt));
        let jh = jr(&(0.5 * w * dt));
        let mut f = M15::identity();
        f.fixed_view_mut::<3, 3>(0, 6).copy_from(&(dt * i3));
        f.fixed_view_mut::<3, 3>(0, 3).copy_from(&(-0.5 * dt * dt * ms * eh));
        f.fixed_view_mut::<3, 3>(0, 9).copy_from(&(-0.5 * dt * dt * mid));
        f.fixed_view_mut::<3, 3>(6, 3).copy_from(&(-dt * ms * eh));
        f.fixed_view_mut::<3, 3>(6, 9).copy_from(&(-dt * mid));
        f.fixed_view_mut::<3, 3>(3, 3).copy_from(&exp_r(&(-w * dt)));
        f.fixed_view_mut::<3, 3>(3, 12).copy_from(&(-dt * jr(&(w * dt))));
        f.fixed_view_mut::<3, 3>(6, 12).copy_from(&(0.5 * dt * dt * ms * jh));
        f.fixed_view_mut::<3, 3>(0, 12).copy_from(&(0.25 * dt * dt * dt * ms * jh));
        if g.earth_on && g.earth_jac {
            // (EARTH) `mul_f_rows` takes the velocity block of F as the identity: the general product instead
            earth_f(&mut f, &eu, &g.earth_c, dt);
            let phi = f * M15::from_fn(|i, j| rows[i][j]);
            for i in 0..15 {
                for j in 0..15 {
                    rows[i][j] = phi[(i, j)];
                }
            }
        } else {
            mul_f_rows(&f, &mut rows);
        }
        x.p += x.v * dt + 0.5 * aw * dt * dt;
        x.v += aw * dt;
        x.r *= exp_r(&(w * dt));
        x.ba += g.ba_rate * dt;
        x.bg += g.bg_rate * dt;
    }
    if let Some(o) = xp {
        *o = x;
    }
    M15::from_fn(|i, j| rows[i][j])
}
/// F Phi for the F of `transition` (identity but for the blocks set there), Phi held by rows (16 entries each, the
/// last one unused): every entry is the sum `mul_f_phi` makes, in its order; a row of the product is a sum of
/// multiples of rows of Phi, which the compiler turns into vector operations over the columns.
fn mul_f_rows(f: &M15, p: &mut [[Real; 16]; 15]) {
    #[inline(always)]
    fn add(s: &mut [Real; 16], c: Real, q: &[Real; 16]) {
        for x in 0..16 {
            s[x] += c * q[x];
        }
    }
    let mut out = [[0.0 as Real; 16]; 9];
    for i in 0..3 {
        // rows 0..3: I p + F03 th + F06 v + F09 ba + F0,12 bg
        let mut s = p[i];
        for k in 3..15 {
            add(&mut s, f[(i, k)], &p[k]);
        }
        out[i] = s;
        // rows 3..6: F33 th + F3,12 bg
        let mut s = [0.0 as Real; 16];
        for k in 3..6 {
            add(&mut s, f[(3 + i, k)], &p[k]);
        }
        for k in 12..15 {
            add(&mut s, f[(3 + i, k)], &p[k]);
        }
        out[3 + i] = s;
        // rows 6..9: F63 th + I v + F69 ba + F6,12 bg
        let mut s = [0.0 as Real; 16];
        for k in 3..6 {
            add(&mut s, f[(6 + i, k)], &p[k]);
        }
        for x in 0..16 {
            s[x] += p[6 + i][x];
        }
        for k in 9..15 {
            add(&mut s, f[(6 + i, k)], &p[k]);
        }
        out[6 + i] = s;
    }
    p[..9].copy_from_slice(&out);
}
/// F Phi for a one-sample transition F: identity but for the blocks (0,3) (0,6) (0,9) (0,12) (3,3) (3,12) (6,3) (6,9)
/// (6,12). The same sums as the full product, without the terms that are exactly zero.
#[cfg(test)]
fn mul_f_phi(f: &M15, phi: &M15) -> M15 {
    let mut out = *phi;
    for c in 0..15 {
        for i in 0..3 {
            // rows 0..3: I p + F03 th + F06 v + F09 ba + F0,12 bg
            let mut s = phi[(i, c)];
            for k in 3..15 {
                s += f[(i, k)] * phi[(k, c)];
            }
            out[(i, c)] = s;
            // rows 3..6: F33 th + F3,12 bg
            let mut s = 0.0;
            for k in 3..6 {
                s += f[(3 + i, k)] * phi[(k, c)];
            }
            for k in 12..15 {
                s += f[(3 + i, k)] * phi[(k, c)];
            }
            out[(3 + i, c)] = s;
            // rows 6..9: F63 th + I v + F69 ba + F6,12 bg
            let mut s = 0.0;
            for k in 3..6 {
                s += f[(6 + i, k)] * phi[(k, c)];
            }
            s += phi[(6 + i, c)];
            for k in 9..15 {
                s += f[(6 + i, k)] * phi[(k, c)];
            }
            out[(6 + i, c)] = s;
        }
    }
    out
}

/// Preintegrated inertial segment with first-order bias correction
#[derive(Clone, Debug)]
pub struct Pre {
    pub t: f64,
    pub dr: M3,
    pub dv: V3,
    pub dp: V3,
    pub ba: V3,
    pub bg: V3,
    pub j: SMatrix<Real, 9, 6>,
}
pub fn pre_raw(imu: &[Imu], ba: &V3, bg: &V3) -> Pre {
    let mut q = Pre { t: 0.0, dr: M3::identity(), dv: V3::zeros(), dp: V3::zeros(), ba: *ba, bg: *bg, j: SMatrix::<Real, 9, 6>::zeros() };
    for im in imu {
        let dt = im.dt as Real;
        let (w, a) = (im.w - bg, im.a - ba);
        let am = q.dr * exp_r(&(0.5 * w * dt)) * a;
        q.dp += q.dv * dt + 0.5 * am * dt * dt;
        q.dv += am * dt;
        q.dr *= exp_r(&(w * dt));
        q.t += im.dt;
    }
    q
}
pub fn make_pre(imu: &[Imu], ba: &V3, bg: &V3) -> Pre {
    let mut q = pre_raw(imu, ba, bg);
    for j in 0..6 {
        let h = crate::prec!(1e-5, 4e-3);
        let mut e = V3::zeros();
        e[j % 3] = h;
        let (a, b) = if j < 3 { (pre_raw(imu, &(ba + e), bg), pre_raw(imu, &(ba - e), bg)) } else { (pre_raw(imu, ba, &(bg + e)), pre_raw(imu, ba, &(bg - e))) };
        let dth = (log_r(&(q.dr.transpose() * a.dr)) - log_r(&(q.dr.transpose() * b.dr))) / (2.0 * h);
        q.j.fixed_view_mut::<3, 1>(0, j).copy_from(&dth);
        q.j.fixed_view_mut::<3, 1>(3, j).copy_from(&((a.dv - b.dv) / (2.0 * h)));
        q.j.fixed_view_mut::<3, 1>(6, j).copy_from(&((a.dp - b.dp) / (2.0 * h)));
    }
    q
}

/// The older of two frames from its successor; the deltas match the estimates (farlift.cpp)
#[derive(Clone, Debug)]
pub struct Link {
    pub t: f64,
    pub dr: M3,
    pub dv: V3,
    pub dp: V3,
    pub ba: V3,
    pub bg: V3,
    pub dba: V3,
    pub dbg: V3,
    pub j: SMatrix<Real, 9, 6>,
}
pub fn make_link(g: &Inertial, x0: &Nav, x1: &Nav, imu: &[Imu]) -> Link {
    let p = make_pre(imu, &x1.ba, &x1.bg);
    let t = p.t as Real;
    Link {
        t: p.t,
        j: p.j,
        dr: x0.r.transpose() * x1.r,
        dv: x0.r.transpose() * (x1.v - x0.v - g.grav * t),
        dp: x0.r.transpose() * (x1.p - x0.p - x0.v * t - 0.5 * g.grav * t * t),
        ba: x1.ba,
        bg: x1.bg,
        dba: x0.ba - x1.ba,
        dbg: x0.bg - x1.bg,
    }
}
pub fn back_link(g: &Inertial, x: &Nav, q: &Link) -> Nav {
    let db = nalgebra::SVector::<Real, 6>::new(x.ba.x - q.ba.x, x.ba.y - q.ba.y, x.ba.z - q.ba.z, x.bg.x - q.bg.x, x.bg.y - q.bg.y, x.bg.z - q.bg.z);
    let c = q.j * db;
    let c0 = V3::new(c[0], c[1], c[2]);
    let c1 = V3::new(c[3], c[4], c[5]);
    let c2 = V3::new(c[6], c[7], c[8]);
    let r = x.r * (q.dr * exp_r(&c0)).transpose();
    let qt = q.t as Real;
    let v = x.v - g.grav * qt - r * (q.dv + c1);
    let p = x.p - v * qt - 0.5 * g.grav * qt * qt - r * (q.dp + c2);
    Nav { p, v, ba: x.ba + q.dba, bg: x.bg + q.dbg, r }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rotations() {
        let w = V3::new(0.3, -0.2, 0.5);
        let r = exp_r(&w);
        assert!((r.transpose() * r - M3::identity()).norm() < crate::tol(1e-14));
        assert!((log_r(&r) - w).norm() < crate::tol(1e-14));
        let q = quat_of(&r);
        assert!((quat_matrix(&q) - r).norm() < crate::tol(1e-14));
        let a = V3::new(0.0, 0.0, 1.0);
        let b = V3::new(0.2, -0.4, 0.7);
        assert!((rot_two_vectors(&a, &b) * a - b.normalize()).norm() < crate::tol(1e-14));
        let e = 1e-6;
        let num = log_r(&(exp_r(&w).transpose() * exp_r(&(w + V3::new(e, 0.0, 0.0))))) / e;
        assert!((jr(&w).column(0) - num).norm() < crate::tol(1e-5));
    }
    #[test]
    fn ba_walk_z_is_the_walk_of_the_third_axis_only() {
        let mut g = Inertial::new(9.81);
        let x = Nav::default();
        let imu: Vec<Imu> = (0..20).map(|k| Imu { a: V3::new(0.3, 0.1 * k as Real, 9.7), w: V3::new(0.2, -0.1, 0.05 * k as Real), dt: 0.005 }).collect();
        let cov = |g: &Inertial| {
            let mut c = M15::zeros();
            predict(g, &x, &imu, 0.03, 0.004, Some(&mut c));
            c
        };
        // not given (negative): the common walk on the three axes, the same numbers as with that value given
        let c0 = cov(&g);
        g.ba_walk_z = g.ba_walk;
        assert_eq!(cov(&g), c0);
        // given: the variance of the third bias grows by its square per second, those of the other two as before
        g.ba_walk_z = 0.05;
        let c1 = cov(&g);
        let t = 20.0 * 0.005;
        assert!((c0[(11, 11)] - g.ba_walk * g.ba_walk * t).abs() < crate::tol(1e-15));
        assert!((c1[(11, 11)] - 0.05 * 0.05 * t).abs() < crate::tol(1e-13));
        assert_eq!((c1[(9, 9)], c1[(10, 10)]), (c0[(9, 9)], c0[(10, 10)]));
        assert_eq!(c1.fixed_view::<3, 3>(12, 12), c0.fixed_view::<3, 3>(12, 12));
    }
    #[test]
    fn transition_is_the_derivative_of_predict() {
        let g = Inertial::new(9.81);
        let mut x = Nav::default();
        x.r = exp_r(&V3::new(0.1, 0.2, -0.3));
        x.v = V3::new(1.0, 0.5, -0.2);
        x.ba = V3::new(0.01, -0.02, 0.03);
        let imu: Vec<Imu> = (0..20).map(|k| Imu { a: V3::new(0.3, 0.1 * k as Real, 9.7), w: V3::new(0.2, -0.1, 0.05 * k as Real), dt: 0.005 }).collect();
        let mut xp = Nav::default();
        let phi = transition(&g, &x, &imu, Some(&mut xp));
        let p0 = predict(&g, &x, &imu, 0.0, 0.0, None);
        assert!(boxminus(&xp, &p0).norm() < crate::tol(1e-14));
        for j in 0..15 {
            let mut e = [0.0; 15];
            e[j] = 1e-6;
            let d = boxminus(&predict(&g, &boxplus(&x, &e), &imu, 0.0, 0.0, None), &p0) / 1e-6;
            assert!((d - phi.column(j)).norm() < crate::tol(1e-5), "column {}", j);
        }
        // the product by rows is the product by entries, to the bit
        let f = M15::from_fn(|i, j| ((i * 15 + j) as Real * 0.37).sin() + if i == j { 1.0 } else { 0.0 });
        let by_entries = mul_f_phi(&f, &phi);
        let mut rows = [[0.0 as Real; 16]; 15];
        for i in 0..15 {
            for j in 0..15 {
                rows[i][j] = phi[(i, j)];
            }
        }
        mul_f_rows(&f, &mut rows);
        for i in 0..15 {
            for j in 0..15 {
                assert!(rows[i][j].to_bits() == by_entries[(i, j)].to_bits(), "entry {} {}", i, j);
            }
        }
        // the full product gives the same transition
        let mut cov = M15::zeros();
        predict(&g, &x, &imu, 1e-3, 1e-4, Some(&mut cov));
        assert!(cov[(0, 0)] > 0.0);
    }
    /// (EARTH) with `earth_jac` the transition is the derivative of `predict` with the Earth terms; the rate is made
    /// a thousand times the Earth's so that a missing derivative shows (without `earth_jac` it must show).
    #[cfg(not(feature = "f32"))]
    #[test]
    fn earth_transition_is_the_derivative_of_predict() {
        let mut g = Inertial::new(9.81);
        let (h, v) = earth_vec(47.4, 33.0);
        g.earth_w = (h + v) * 1000.0;
        g.earth_c = (h + v) * 1000.0;
        g.earth_on = true;
        let mut x = Nav::default();
        x.r = exp_r(&V3::new(0.1, 0.2, -0.3));
        x.v = V3::new(1.0, 0.5, -0.2);
        let imu: Vec<Imu> = (0..200).map(|k| Imu { a: V3::new(0.3, 0.001 * k as Real, 9.7), w: V3::new(0.2, -0.1, 0.005 * k as Real), dt: 0.005 }).collect();
        for jac in [true, false] {
            g.earth_jac = jac;
            let mut xp = Nav::default();
            let phi = transition(&g, &x, &imu, Some(&mut xp));
            let p0 = predict(&g, &x, &imu, 0.0, 0.0, None);
            assert!(boxminus(&xp, &p0).norm() < 1e-14);
            let mut worst: Real = 0.0;
            for j in 0..15 {
                let mut e = [0.0; 15];
                e[j] = 1e-6;
                let d = boxminus(&predict(&g, &boxplus(&x, &e), &imu, 0.0, 0.0, None), &p0) / 1e-6;
                worst = worst.max((d - phi.column(j)).norm());
            }
            eprintln!("earth transition, derivatives {}: largest column error {:e}", jac, worst);
            if jac {
                assert!(worst < 2e-5, "{}", worst);
            } else {
                assert!(worst > 1e-2, "{}", worst);
            }
        }
    }
    /// (EARTH) first principles: a body moving in a frame that turns with the Earth, simulated in INERTIAL space:
    /// positions r_I = C(t) (r0 + Q p(t)), attitudes R_I = C(t) Q R(t), C(t) the rotation by (rate x t) about the
    /// Earth's axis, counter-clockwise seen from above the north pole (the Earth turns eastwards), gravity central.
    /// The samples are what the sensors measure there: the rate of R_I in the body, and R_I' (r_I'' - g(r_I)), with
    /// r_I'' from the product rule alone. The world frame W (Q) has z along the plumb line of the site (central
    /// gravity minus centripetal acceleration) and north at `nd` degrees from x towards y. `predict` with the Earth
    /// terms must give p(t), R(t); without the gyroscope term the attitude must be off by +w_E t in the world (the
    /// estimate turns with the Earth, counter-clockwise seen from above in the north); without the Coriolis term
    /// the position by the double integral of +2 w_E x v.
    #[cfg(not(feature = "f32"))]
    #[test]
    fn earth_terms_against_inertial_space() {
        type M = nalgebra::Matrix3<f64>;
        type V = nalgebra::Vector3<f64>;
        let (om, mu, re) = (EARTH_RATE, 3.986004418e14_f64, 6.371e6_f64);
        let k = V::new(0.0, 0.0, 1.0);
        let rot = |ax: &V, ang: f64| -> M { nalgebra::Rotation3::from_axis_angle(&nalgebra::Unit::new_normalize(*ax), ang).into_inner() };
        let latc = 47.4_f64.to_radians();
        let r0 = re * V::new(latc.cos(), 0.0, latc.sin());
        let omv = om * k;
        let g_eff = -mu * r0 / r0.norm().powi(3) - omv.cross(&omv.cross(&r0));
        let up = -g_eff / g_eff.norm();
        let east = k.cross(&up).normalize();
        let north = up.cross(&east);
        let west = -east;
        for nd in [0.0_f64, 70.0, 200.0] {
            let a = nd.to_radians();
            let xw = a.cos() * north - a.sin() * west;
            let yw = a.sin() * north + a.cos() * west;
            let q = M::from_columns(&[xw, yw, up]);
            assert!((q.determinant() - 1.0).abs() < 1e-12);
            // the motion in W
            let pos = |t: f64| V::new(1.8 * t + 0.4 * (0.7 * t).sin(), -0.9 * t, 0.3 * (1.1 * t).sin());
            let vel = |t: f64| V::new(1.8 + 0.28 * (0.7 * t).cos(), -0.9, 0.33 * (1.1 * t).cos());
            let acc = |t: f64| V::new(-0.196 * (0.7 * t).sin(), 0.0, -0.363 * (1.1 * t).sin());
            let att = |t: f64| rot(&V::new(0.0, 0.0, 1.0), 0.5 * t) * rot(&V::new(0.0, 1.0, 0.0), 0.4 * (0.9 * t).sin()) * rot(&V::new(1.0, 0.0, 0.0), 0.3 * (0.6 * t).cos());
            let c = |t: f64| rot(&k, om * t);
            let r_i = |t: f64| c(t) * q * att(t);
            let (dt, n) = (0.001_f64, 30000usize);
            let mut imu = Vec::with_capacity(n);
            let mut defl = V::zeros(); // double integral of 2 w_E x v in W
            let mut dv = V::zeros();
            let we_w = q.transpose() * omv;
            for i in 0..n {
                let (t0, tm, t1) = (i as f64 * dt, (i as f64 + 0.5) * dt, (i as f64 + 1.0) * dt);
                let dr = r_i(t0).transpose() * r_i(t1);
                let w = nalgebra::Rotation3::from_matrix_unchecked(dr).scaled_axis() / dt;
                let qq = r0 + q * pos(tm);
                let (qd, qdd) = (q * vel(tm), q * acc(tm));
                let rdd = c(tm) * (qdd + 2.0 * omv.cross(&qd) + omv.cross(&omv.cross(&qq)));
                let ri = c(tm) * qq;
                let f = rdd + mu * ri / ri.norm().powi(3);
                let ab = r_i(tm).transpose() * f;
                imu.push(Imu { a: V3::new(ab.x, ab.y, ab.z), w: V3::new(w.x, w.y, w.z), dt });
                let cor = 2.0 * we_w.cross(&vel(tm));
                defl += dv * dt + 0.5 * cor * dt * dt;
                dv += cor * dt;
            }
            let t_end = n as f64 * dt;
            let lat_model = up.dot(&k).asin().to_degrees();
            let (h, v) = earth_vec(lat_model, nd);
            assert!(((h + v) - V3::new(we_w.x, we_w.y, we_w.z)).norm() < 1e-12, "earth_vec against the axis in W");
            let mut x0 = Nav::default();
            x0.p = pos(0.0);
            x0.v = vel(0.0);
            x0.r = att(0.0);
            let run = |gyro: bool, cor: bool| -> (V3, V3) {
                let mut g = Inertial::new(g_eff.norm());
                g.earth_on = gyro || cor;
                if gyro {
                    g.earth_w = h + v;
                }
                if cor {
                    g.earth_c = h + v;
                }
                let xe = predict(&g, &x0, &imu, 0.0, 0.0, None);
                // attitude error as a rotation vector in the world: R_est = exp(e) R_true
                (log_r(&(xe.r * att(t_end).transpose())), xe.p - pos(t_end))
            };
            let (e_full, p_full) = run(true, true);
            let (e_nocor, p_nocor) = run(true, false);
            let (e_none, _) = run(false, false);
            eprintln!("north {} deg: full model: attitude {:e} rad, position {:e} m; no Coriolis: position error {:?}, expected {:?}; nothing: attitude error {:?}, expected {:?}", nd, e_full.norm(), p_full.norm(), p_nocor.as_slice(), defl.as_slice(), e_none.as_slice(), (we_w * t_end).as_slice());
            assert!(e_full.norm() < 2e-6, "attitude with the full model {}", e_full.norm());
            assert!(p_full.norm() < 0.02, "position with the full model {}", p_full.norm());
            assert!(e_nocor.norm() < 2e-6);
            assert!((p_nocor - p_full - defl).norm() < 0.05 * defl.norm(), "Coriolis deflection");
            assert!(defl.norm() > 0.05);
            assert!((e_none - we_w * t_end).norm() < 0.03 * (we_w * t_end).norm(), "attitude without the Earth's rate");
            assert!(e_none.z > 0.0);
        }
    }
}
