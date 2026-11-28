//! Motion of the body in a small interval around a frame's stamp, from the inertial samples: where the body is at
//! `stamp + tau` relative to the frame's state. The idea of VI-BA's `RollingShutterData`
//! (lib/motion/preintegration/RollingShutterData.{h,cpp}): integrate the samples (with the current biases and IMU
//! calibration) backwards and forwards from the frame's time, keep the result at the sample boundaries, and evaluate
//! at any offset inside by integrating the sample of that interval for the remaining time. Used by pls.rs for the
//! per-observation time of the parasitic-light model; it is what a rolling-shutter camera needs as well.
//!
//! Relative to the frame's state (R, p, v) at the stamp, with the samples (w, a: rate and specific force, biases
//! removed) taken as constant over their intervals (as `nav::predict` takes them):
//!
//!    Rm(tau) = R' R(t + tau)                         dRm = Rm [w]x
//!    Vm(tau) = R' (v(t + tau) - v - g tau)           dVm = Rm a
//!    Pm(tau) = R' (p(t + tau) - p - v tau - g tau^2 / 2)      dPm = Vm
//!
//! so that the body at stamp + tau is  R Rm(tau),  p + R u(tau),  u(tau) = R'v tau + R'g tau^2 / 2 + Pm(tau).
//! One step of length d (either sign) with a sample: A = Rm Exp(w d / 2) a, Rm <- Rm Exp(w d), Pm <- Pm + Vm d +
//! A d^2 / 2, Vm <- Vm + A d (the midpoint rule of `predict`; stepping back over an interval and forward again
//! returns the same numbers). Outside the interval the first / last sample is held (VI-BA throws there).
use crate::Real;
use crate::mat::*;
use crate::nav::{exp_r, Imu};

#[derive(Clone, Debug, Default)]
pub struct RsTab {
    /// sample boundaries (s against the stamp, ascending; one of them is 0)
    pub t: Vec<Real>,
    /// Rm, Vm, Pm at the boundaries
    pub r: Vec<M3>,
    pub v: Vec<V3>,
    pub p: Vec<V3>,
    /// rate and specific force of the interval after each boundary but the last
    pub w: Vec<V3>,
    pub a: Vec<V3>,
    /// velocity and gravity in the body frame at the stamp (R'v, R'g)
    pub vb: V3,
    pub gb: V3,
    /// regular grid from 0, step `h`: int_0^tau Rm', int_0^tau Rm' u (for means over an interval)
    pub h: Real,
    pub ir: Vec<M3>,
    pub iu: Vec<V3>,
}

#[inline]
fn step(r: &M3, v: &V3, p: &V3, w: &V3, a: &V3, d: Real) -> (M3, V3, V3) {
    let acc = r * (exp_r(&(w * (0.5 * d))) * a);
    (r * exp_r(&(w * d)), v + acc * d, p + v * d + acc * (0.5 * d * d))
}

impl RsTab {
    /// `before`: the samples that end at the stamp, in time order; `after`: those that start at it. `fix`: a sample
    /// as it is integrated (calibration applied, biases removed): (rate, specific force). `grid`: the integrals of
    /// the regular grid are made up to this time (0: none), step `h`.
    pub fn build(before: &[Imu], after: &[Imu], fix: impl Fn(&Imu) -> (V3, V3), vb: V3, gb: V3, grid: Real, h: Real) -> RsTab {
        let (nb, na) = (before.len(), after.len());
        let n = nb + na;
        let mut tab = RsTab { vb, gb, h, ..Default::default() };
        tab.t = vec![0.0; n + 1];
        tab.r = vec![M3::identity(); n + 1];
        tab.v = vec![V3::zeros(); n + 1];
        tab.p = vec![V3::zeros(); n + 1];
        tab.w = vec![V3::zeros(); n.max(1)];
        tab.a = vec![V3::zeros(); n.max(1)];
        // backwards from the stamp (boundary nb)
        for k in (0..nb).rev() {
            let (w, a) = fix(&before[k]);
            let d = -(before[k].dt as Real);
            let (r, v, p) = step(&tab.r[k + 1], &tab.v[k + 1], &tab.p[k + 1], &w, &a, d);
            tab.t[k] = tab.t[k + 1] + d;
            tab.r[k] = r;
            tab.v[k] = v;
            tab.p[k] = p;
            tab.w[k] = w;
            tab.a[k] = a;
        }
        for k in 0..na {
            let (w, a) = fix(&after[k]);
            let d = after[k].dt as Real;
            let i = nb + k;
            let (r, v, p) = step(&tab.r[i], &tab.v[i], &tab.p[i], &w, &a, d);
            tab.t[i + 1] = tab.t[i] + d;
            tab.r[i + 1] = r;
            tab.v[i + 1] = v;
            tab.p[i + 1] = p;
            tab.w[i] = w;
            tab.a[i] = a;
        }
        if grid > 0.0 && h > 0.0 {
            let m = (grid / h).ceil() as usize;
            tab.ir = Vec::with_capacity(m + 1);
            tab.iu = Vec::with_capacity(m + 1);
            let (mut sr, mut su) = (M3::zeros(), V3::zeros());
            let (mut pr, mut pu) = (M3::identity(), V3::zeros());
            tab.ir.push(sr);
            tab.iu.push(su);
            for j in 1..=m {
                let (rm, u) = tab.pose(j as Real * h);
                let rt = rm.transpose();
                let ru = rt * u;
                sr += (pr + rt) * (0.5 * h);
                su += (pu + ru) * (0.5 * h);
                tab.ir.push(sr);
                tab.iu.push(su);
                pr = rt;
                pu = ru;
            }
        }
        tab
    }
    /// index of the interval that holds tau (the first / last one outside)
    #[inline]
    fn seg(&self, tau: Real) -> usize {
        let n = self.t.len() - 1;
        if n <= 1 {
            return 0;
        }
        // (a handful of boundaries: a linear scan from the one at the stamp would do; binary search)
        let (mut lo, mut hi) = (0usize, n);
        while hi - lo > 1 {
            let mid = (lo + hi) / 2;
            if self.t[mid] <= tau {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        lo
    }
    /// (Rm, Vm, Pm) at tau, and the rate there
    #[inline]
    pub fn eval(&self, tau: Real) -> (M3, V3, V3, V3) {
        if self.t.len() < 2 {
            return (M3::identity(), V3::zeros(), V3::zeros(), V3::zeros());
        }
        let k = self.seg(tau);
        let (r, v, p) = step(&self.r[k], &self.v[k], &self.p[k], &self.w[k], &self.a[k], tau - self.t[k]);
        (r, v, p, self.w[k])
    }
    /// the body at stamp + tau against the frame's state: (Rm, u), R(t + tau) = R Rm, p(t + tau) = p + R u
    #[inline]
    pub fn pose(&self, tau: Real) -> (M3, V3) {
        let (r, _, p, _) = self.eval(tau);
        (r, self.vb * tau + self.gb * (0.5 * tau * tau) + p)
    }
    /// rate at the stamp (the sample after it)
    #[inline]
    pub fn rate0(&self) -> V3 {
        if self.t.len() < 2 {
            V3::zeros()
        } else {
            self.w[self.seg(0.0)]
        }
    }
    #[inline]
    fn cum(&self, tau: Real) -> (M3, V3) {
        let m = self.ir.len() - 1;
        let x = (tau / self.h).max(0.0).min(m as Real);
        let j = (x as usize).min(m - 1);
        let f = x - j as Real;
        (self.ir[j] + (self.ir[j + 1] - self.ir[j]) * f, self.iu[j] + (self.iu[j + 1] - self.iu[j]) * f)
    }
    /// means of Rm' and of Rm' u over [ta, tb] (inside the grid; clipped to it)
    #[inline]
    pub fn mean(&self, ta: Real, tb: Real) -> (M3, V3) {
        if self.ir.len() < 2 {
            return (M3::identity(), V3::zeros());
        }
        let end = (self.ir.len() - 1) as Real * self.h;
        let (ta, tb) = (ta.max(0.0).min(end), tb.max(0.0).min(end));
        if tb - ta < 1e-9 {
            let (rm, u) = self.pose(tb);
            let rt = rm.transpose();
            return (rt, rt * u);
        }
        let (ra, ua) = self.cum(ta);
        let (rb, ub) = self.cum(tb);
        ((rb - ra) / (tb - ta), (ub - ua) / (tb - ta))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn samples(n: usize, dt: f64, w: impl Fn(f64) -> V3, a: impl Fn(f64) -> V3, t0: f64) -> Vec<Imu> {
        (0..n).map(|k| Imu { w: w(t0 + (k as f64 + 0.5) * dt), a: a(t0 + (k as f64 + 0.5) * dt), dt }).collect()
    }
    /// constant rate and specific force: the closed form; backwards and forwards agree at the boundaries
    #[test]
    fn constant_signal() {
        let (w, a) = (V3::new(0.4, -2.0, 1.0), V3::new(0.5, 9.0, -3.0));
        let before = samples(6, 1e-3, |_| w, |_| a, -6e-3);
        let after = samples(12, 1e-3, |_| w, |_| a, 0.0);
        let tab = RsTab::build(&before, &after, |im| (im.w, im.a), V3::new(1.0, 0.2, -0.1), V3::new(0.0, -9.8, 0.3), 12e-3, 0.25e-3);
        for &tau in &[-5.5e-3, -1e-3, 0.0, 0.4e-3, 3.3e-3, 11.9e-3] {
            let (r, v, p, wr) = tab.eval(tau);
            assert!((r - exp_r(&(w * tau as Real))).norm() < crate::tol(1e-12), "rotation at {}", tau);
            assert!((wr - w).norm() == 0.0);
            // (velocity and position against the same signal integrated in steps of a microsecond)
            let (mut rr, mut vv, mut pp) = (M3::identity(), V3::zeros(), V3::zeros());
            let m = (tau.abs() / 1e-6).round() as usize;
            for _ in 0..m {
                let (a1, b1, c1) = step(&rr, &vv, &pp, &w, &a, tau / m.max(1) as Real);
                rr = a1;
                vv = b1;
                pp = c1;
            }
            assert!((v - vv).norm() < crate::tol(1e-7) && (p - pp).norm() < crate::tol(1e-8), "{} {}", (v - vv).norm(), (p - pp).norm());
        }
        // the mean of Rm' over an interval against a fine sum
        let (ta, tb) = (0.5e-3, 9.7e-3);
        let (mr, mu) = tab.mean(ta, tb);
        let (mut sr, mut su) = (M3::zeros(), V3::zeros());
        let n = 2000;
        for k in 0..n {
            let (rm, u) = tab.pose(ta + (k as Real + 0.5) * (tb - ta) / n as Real);
            sr += rm.transpose() / n as Real;
            su += rm.transpose() * u / n as Real;
        }
        // (linear interpolation of the cumulative integrals inside a grid cell: 2e-6 rad, 0.0005 px)
        assert!((mr - sr).norm() < crate::tol(5e-6) && (mu - su).norm() < crate::tol(2e-6), "{} {}", (mr - sr).norm(), (mu - su).norm());
    }
    /// a rate that changes from sample to sample: the table is the product of the samples' rotations
    #[test]
    fn varying_rate() {
        let wf = |t: f64| V3::new((1.0 + 200.0 * t) as Real, (-2.0 + 50.0 * t) as Real, 0.5);
        let before = samples(5, 1e-3, wf, |_| V3::zeros(), -5e-3);
        let after = samples(8, 1e-3, wf, |_| V3::zeros(), 0.0);
        let tab = RsTab::build(&before, &after, |im| (im.w, im.a), V3::zeros(), V3::zeros(), 0.0, 0.0);
        let mut r = M3::identity();
        for im in &after[..3] {
            r *= exp_r(&(im.w * im.dt as Real));
        }
        r *= exp_r(&(after[3].w * 0.4e-3));
        assert!((tab.eval(3.4e-3).0 - r).norm() < crate::tol(1e-13));
        let mut rb = M3::identity();
        for im in before[2..].iter().rev() {
            rb *= exp_r(&(-im.w * im.dt as Real));
        }
        assert!((tab.eval(-3e-3).0 - rb).norm() < crate::tol(1e-13));
        // held outside
        assert!((tab.eval(9e-3).0 - tab.eval(8e-3).0 * exp_r(&(after[7].w * 1e-3))).norm() < crate::tol(1e-13));
    }
}
