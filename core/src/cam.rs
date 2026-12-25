//! Camera models. Everything the estimator knows about cameras is in this module, so that it can be replaced by the
//! `models` crate later.
//!  - `Camera` (core.hpp): the ideal camera the estimator works with. Observations are "whitened ideal image
//!    coordinates": 300 x (the normalized image point, or the equidistant-like fisheye point with KB=1) / sigma, so
//!    that their noise is one unit.
//!  - `Kb` (photo.hpp, `photo::KB`): the model of the real camera, pixels <-> unit rays, used by the loader of the
//!    observation log: Kannala-Brandt with four coefficients, or (PHARIA=1) the FisheyeRadTanThinPrism model of
//!    Project Aria (six radial coefficients, tangential, thin prism), or (PHRADTAN=1) the pinhole model with
//!    radial and tangential distortion (k1 k2 p1 p2, as OpenCV and the EuRoC and KITTI calibration files).
use crate::Real;
use crate::mat::*;
use nalgebra::Matrix2;

#[derive(Clone, Copy, Debug)]
pub struct Camera {
    pub kb: bool,
    pub sigma: Real,
}
impl Default for Camera {
    fn default() -> Self {
        Camera { kb: false, sigma: 1.0 }
    }
}
impl Camera {
    /// whitened ideal image coordinates of a point in the camera frame, and their derivative by the point
    pub fn project(&self, q: &V3, jac: Option<&mut M23>) -> V2 {
        let (x, y, z) = (q.x, q.y, q.z);
        let out;
        let want = jac.is_some();
        let mut j = M23::zeros();
        if !self.kb {
            out = 300.0 * V2::new(x / z, y / z);
            if want {
                j = M23::new(300.0 / z, 0.0, -300.0 * x / (z * z), 0.0, 300.0 / z, -300.0 * y / (z * z));
            }
        } else {
            let r = x.hypot(y);
            if r < 1e-10 {
                out = 300.0 * V2::new(x / z, y / z);
                if want {
                    j = M23::new(300.0 / z, 0.0, 0.0, 0.0, 300.0 / z, 0.0);
                }
            } else {
                let t = r.atan2(z);
                let t2 = t * t;
                let g = t * (1.0 + 0.01 * t2 - 0.002 * t2 * t2);
                let dg = 1.0 + 0.03 * t2 - 0.01 * t2 * t2;
                let s = g / r;
                out = 300.0 * s * V2::new(x, y);
                if want {
                    let dtdr = z / (r * r + z * z);
                    let dtdz = -r / (r * r + z * z);
                    let dsdr = dg * dtdr / r - g / (r * r);
                    let dsdz = dg * dtdz / r;
                    let xy = V2::new(x, y);
                    let left = 300.0 * (s * Matrix2::identity() + dsdr / r * xy * xy.transpose());
                    j.fixed_view_mut::<2, 2>(0, 0).copy_from(&left);
                    j.fixed_view_mut::<2, 1>(0, 2).copy_from(&(300.0 * dsdz * xy));
                }
            }
        }
        if let Some(jo) = jac {
            *jo = j / self.sigma;
        }
        out / self.sigma
    }
    /// the ray (x, y, 1) of whitened ideal image coordinates
    pub fn unproject(&self, z: &V2) -> V3 {
        let p = z * self.sigma / 300.0;
        let r = p.norm();
        if !self.kb || r < 1e-12 {
            return V3::new(p.x, p.y, 1.0);
        }
        let mut t = r;
        for _ in 0..12 {
            let t2 = t * t;
            t -= (t * (1.0 + 0.01 * t2 - 0.002 * t2 * t2) - r) / (1.0 + 0.03 * t2 - 0.01 * t2 * t2);
        }
        V3::new(p.x * t.tan() / r, p.y * t.tan() / r, 1.0)
    }
}

/// The real camera: pixels <-> unit rays
#[derive(Clone, Copy, Debug)]
pub struct Kb {
    pub fx: Real,
    pub fy: Real,
    pub cx: Real,
    pub cy: Real,
    pub k: [Real; 4],
    /// Project Aria model (the Kannala-Brandt coefficients `k` are then not used)
    pub aria: bool,
    pub ak: [Real; 6],
    pub ap: [Real; 2],
    pub as_: [Real; 4],
    pub th_max: Real,
    /// pinhole with radial-tangential distortion: `k` holds k1 k2 p1 p2 and `ak[0]` k3 (neither Kannala-Brandt nor
    /// Aria then); `th_max` is the angle from the axis up to which the model is used (`radtan_limit`)
    pub radtan: bool,
}
impl Default for Kb {
    fn default() -> Self {
        Kb { fx: 0.0, fy: 0.0, cx: 0.0, cy: 0.0, k: [0.0; 4], aria: false, ak: [0.0; 6], ap: [0.0; 2], as_: [0.0; 4], th_max: 1.45, radtan: false }
    }
}
impl Kb {
    /// distorted normalized image point from the undistorted fisheye point xr (tangential + thin prism), and its Jacobian
    pub fn aria_dist(&self, xr: &V2, jac: Option<&mut Matrix2<Real>>) -> V2 {
        let (ap, a) = (&self.ap, &self.as_);
        let r2 = xr.norm_squared();
        let r4 = r2 * r2;
        let tp = 2.0 * (xr.x * ap[0] + xr.y * ap[1]);
        let u = V2::new(xr.x + tp * xr.x + r2 * ap[0] + a[0] * r2 + a[1] * r4, xr.y + tp * xr.y + r2 * ap[1] + a[2] * r2 + a[3] * r4);
        if let Some(j) = jac {
            let (dx, dy) = (2.0 * xr.x, 2.0 * xr.y); // d r2
            j[(0, 0)] = 1.0 + tp + 2.0 * ap[0] * xr.x + dx * (ap[0] + a[0] + 2.0 * a[1] * r2);
            j[(0, 1)] = 2.0 * ap[1] * xr.x + dy * (ap[0] + a[0] + 2.0 * a[1] * r2);
            j[(1, 0)] = 2.0 * ap[0] * xr.y + dx * (ap[1] + a[2] + 2.0 * a[3] * r2);
            j[(1, 1)] = 1.0 + tp + 2.0 * ap[1] * xr.y + dy * (ap[1] + a[2] + 2.0 * a[3] * r2);
        }
        u
    }
    /// theta (1 + sum ak theta^(2i+2)), and its derivative
    pub fn aria_rad(&self, th: Real, d: Option<&mut Real>) -> Real {
        let t2 = th * th;
        let (mut a, mut da, mut p) = (1.0, 1.0, t2);
        for i in 0..6 {
            a += self.ak[i] * p;
            da += (2 * i + 3) as Real * self.ak[i] * p;
            p *= t2;
        }
        if let Some(d) = d {
            *d = da;
        }
        th * a
    }
    fn proj_aria(&self, q: &V3) -> (V2, bool) {
        let r = q.x.hypot(q.y);
        let th = r.atan2(q.z);
        let s = if r > 1e-12 { self.aria_rad(th, None) / r } else { 0.0 };
        let u = self.aria_dist(&V2::new(s * q.x, s * q.y), None);
        (V2::new(self.fx * u.x + self.cx, self.fy * u.y + self.cy), th < self.th_max)
    }
    fn unproj_aria(&self, px: &V2) -> V3 {
        let u = V2::new((px.x - self.cx) / self.fx, (px.y - self.cy) / self.fy);
        let mut xr = u;
        for _ in 0..20 {
            // Newton on the tangential + thin-prism part
            let mut j = Matrix2::zeros();
            let e = self.aria_dist(&xr, Some(&mut j)) - u;
            // (inverse of a 2x2 matrix as Eigen writes it)
            let invdet = 1.0 / (j[(0, 0)] * j[(1, 1)] - j[(1, 0)] * j[(0, 1)]);
            let ji = Matrix2::new(j[(1, 1)] * invdet, -j[(0, 1)] * invdet, -j[(1, 0)] * invdet, j[(0, 0)] * invdet);
            xr -= ji * e;
            if e.norm_squared() < crate::prec!(1e-28, 1e-13) {
                break;
            }
        }
        let rd = xr.norm();
        if rd < 1e-12 {
            return V3::new(0.0, 0.0, 1.0);
        }
        let mut th = rd;
        for _ in 0..20 {
            // Newton on the radial polynomial
            let mut d = 0.0;
            let f = self.aria_rad(th, Some(&mut d)) - rd;
            th -= f / d;
            if f.abs() < crate::prec!(1e-15, 1e-7) {
                break;
            }
        }
        V3::new(th.sin() * xr.x / rd, th.sin() * xr.y / rd, th.cos())
    }
    /// distorted normalized image point of the normalized image point (x, y) (radial-tangential model)
    fn radtan_dist(&self, x: Real, y: Real) -> (Real, Real) {
        let ([k1, k2, p1, p2], k3) = (self.k, self.ak[0]);
        let r2 = x * x + y * y;
        let cd = 1.0 + r2 * (k1 + r2 * (k2 + k3 * r2));
        (x * cd + 2.0 * p1 * x * y + p2 * (r2 + 2.0 * x * x), y * cd + p1 * (r2 + 2.0 * y * y) + 2.0 * p2 * x * y)
    }
    /// The angle from the axis up to which the radial-tangential model is used: where the distorted radius still
    /// grows with the radius, at most `cap` and at most 1.3 (the model has no rays from the side).
    pub fn radtan_limit(&self, cap: Real) -> Real {
        let ([k1, k2, _, _], k3) = (self.k, self.ak[0]);
        let (mut th, cap) = (0.0 as Real, cap.min(1.3));
        while th + 0.005 < cap {
            let r = (th + 0.005).tan();
            let r2 = r * r;
            if 1.0 + r2 * (3.0 * k1 + r2 * (5.0 * k2 + 7.0 * k3 * r2)) < 0.05 {
                break;
            }
            th += 0.005;
        }
        th
    }
    fn proj_radtan(&self, q: &V3) -> (V2, bool) {
        let r = q.x.hypot(q.y);
        if !(q.z > 1e-9) || r.atan2(q.z) >= self.th_max {
            return (V2::zeros(), false);
        }
        let (xd, yd) = self.radtan_dist(q.x / q.z, q.y / q.z);
        (V2::new(self.fx * xd + self.cx, self.fy * yd + self.cy), true)
    }
    fn unproj_radtan(&self, px: &V2) -> V3 {
        let (xd, yd) = ((px.x - self.cx) / self.fx, (px.y - self.cy) / self.fy);
        let ([k1, k2, p1, p2], k3) = (self.k, self.ak[0]);
        // Newton on the two equations (the Jacobian of the distortion written out)
        let (mut x, mut y) = (xd, yd);
        for _ in 0..30 {
            let (fx, fy) = self.radtan_dist(x, y);
            let (ex, ey) = (fx - xd, fy - yd);
            let r2 = x * x + y * y;
            let cd = 1.0 + r2 * (k1 + r2 * (k2 + k3 * r2));
            let dcd = 2.0 * (k1 + r2 * (2.0 * k2 + 3.0 * k3 * r2)); // d cd / d r2, times 2: with x or y gives d cd / dx, / dy
            let j00 = cd + x * x * dcd + 2.0 * p1 * y + 6.0 * p2 * x;
            let j01 = x * y * dcd + 2.0 * p1 * x + 2.0 * p2 * y;
            let j10 = x * y * dcd + 2.0 * p1 * x + 2.0 * p2 * y;
            let j11 = cd + y * y * dcd + 6.0 * p1 * y + 2.0 * p2 * x;
            let det = j00 * j11 - j01 * j10;
            if !(det.abs() > 1e-12) {
                break;
            }
            x -= (j11 * ex - j01 * ey) / det;
            y -= (-j10 * ex + j00 * ey) / det;
            if ex * ex + ey * ey < crate::prec!(1e-28, 1e-13) {
                break;
            }
        }
        V3::new(x, y, 1.0).normalize()
    }
    /// pixel of a point in the camera frame; false outside the field of view
    pub fn proj(&self, q: &V3) -> (V2, bool) {
        if self.aria {
            return self.proj_aria(q);
        }
        if self.radtan {
            return self.proj_radtan(q);
        }
        let k = &self.k;
        let r = q.x.hypot(q.y);
        let th = r.atan2(q.z);
        let t2 = th * th;
        let dd = th * (1.0 + t2 * (k[0] + t2 * (k[1] + t2 * (k[2] + t2 * k[3]))));
        let s = if r > 1e-12 { dd / r } else { 0.0 };
        (V2::new(self.fx * s * q.x + self.cx, self.fy * s * q.y + self.cy), th < 1.75)
    }
    /// unit ray of a pixel
    pub fn unproj(&self, px: &V2) -> V3 {
        if self.aria {
            return self.unproj_aria(px);
        }
        if self.radtan {
            return self.unproj_radtan(px);
        }
        let k = &self.k;
        let (mx, my) = ((px.x - self.cx) / self.fx, (px.y - self.cy) / self.fy);
        let rd = mx.hypot(my);
        let mut th = rd;
        for _ in 0..10 {
            let t2 = th * th;
            let f = th * (1.0 + t2 * (k[0] + t2 * (k[1] + t2 * (k[2] + t2 * k[3])))) - rd;
            let df = 1.0 + t2 * (3.0 * k[0] + t2 * (5.0 * k[1] + t2 * (7.0 * k[2] + t2 * 9.0 * k[3])));
            th -= f / df;
        }
        if rd < 1e-12 {
            return V3::new(0.0, 0.0, 1.0);
        }
        V3::new(th.sin() * mx / rd, th.sin() * my / rd, th.cos())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn project_unproject() {
        for kb in [false, true] {
            let c = Camera { kb, sigma: 0.37 };
            let q = V3::new(0.3, -0.2, 1.0);
            let mut j = M23::zeros();
            let z = c.project(&q, Some(&mut j));
            assert!((c.unproject(&z) - q).norm() < crate::tol(1e-12));
            for a in 0..3 {
                let mut e = V3::zeros();
                e[a] = 1e-6;
                let num = (c.project(&(q + e), None) - c.project(&(q - e), None)) / 2e-6;
                assert!((num - j.column(a)).norm() < crate::tol(1e-5));
            }
        }
        let mut k = Kb { fx: 240.0, fy: 240.0, cx: 320.0, cy: 240.0, aria: true, ..Default::default() };
        k.ak = [0.1, -0.02, 0.003, 0.0, 0.0, 0.0];
        k.ap = [1e-3, -2e-3];
        k.as_ = [1e-3, 0.0, -1e-3, 0.0];
        let ray = V3::new(0.4, -0.3, 0.8).normalize();
        let (px, ok) = k.proj(&ray);
        assert!(ok && (k.unproj(&px) - ray).norm() < crate::tol(1e-12));
    }

    /// the radial-tangential model: against the numbers OpenCV's formula gives by hand, back through the inverse,
    /// and the limit of its field of view
    #[test]
    fn radtan() {
        let mut k = Kb { fx: 458.654, fy: 457.296, cx: 367.215, cy: 248.375, radtan: true, ..Default::default() };
        k.k = [-0.28340811, 0.07395907, 0.00019359, 1.76187114e-05];
        // (with these coefficients the distorted radius grows everywhere: the limit is the cap; with k1 alone it
        // stops growing at r^2 = 0.95 / 0.9, an angle of 0.799)
        k.th_max = k.radtan_limit(1.45);
        assert!((k.th_max - 1.3).abs() < 0.006, "{}", k.th_max);
        let k1 = Kb { k: [-0.3, 0.0, 0.0, 0.0], radtan: true, ..k };
        assert!((k1.radtan_limit(1.45) - 0.799).abs() < 0.006, "{}", k1.radtan_limit(1.45));
        let q = V3::new(0.3, -0.2, 1.0);
        let (px, ok) = k.proj(&q);
        // by hand: r2 = 0.13, cd = 1 - 0.28340811 * 0.13 + 0.07395907 * 0.0169 = 0.964406854
        let cd = 1.0 + 0.13 * (-0.28340811 + 0.07395907 * 0.13);
        let xd = 0.3 * cd + 2.0 * 0.00019359 * 0.3 * -0.2 + 1.76187114e-05 * (0.13 + 2.0 * 0.09);
        let yd = -0.2 * cd + 0.00019359 * (0.13 + 2.0 * 0.04) + 2.0 * 1.76187114e-05 * 0.3 * -0.2;
        assert!(ok && (px.x - (458.654 * xd + 367.215)).abs() < crate::tol(1e-9) && (px.y - (457.296 * yd + 248.375)).abs() < crate::tol(1e-9));
        // (also with a third radial coefficient, as the calibration files of KITTI have)
        let mut k5 = k;
        k5.k = [-0.3745594, 0.2049385, 0.001110145, 0.001379375];
        k5.ak[0] = -0.07084798;
        for (m, name) in [(k, "four coefficients"), (k5, "five")] {
            for ray in [V3::new(0.3, -0.2, 1.0), V3::new(-0.6, 0.45, 1.0), V3::new(0.0, 0.0, 1.0), V3::new(0.01, 0.7, 1.0)] {
                let ray = ray.normalize();
                let (px, ok) = m.proj(&ray);
                assert!(ok && (m.unproj(&px) - ray).norm() < crate::tol(1e-10), "{} {:?}", name, ray);
            }
        }
        let (a, b) = (k.proj(&V3::new(0.5, 0.3, 1.0)).0, k5.proj(&V3::new(0.5, 0.3, 1.0)).0);
        assert!((a - b).norm() > 1.0);
        // behind the camera and beyond the limit: no pixel
        assert!(!k.proj(&V3::new(0.1, 0.1, -1.0)).1 && !k.proj(&V3::new(5.0, 0.0, 1.0)).1);
    }
}
